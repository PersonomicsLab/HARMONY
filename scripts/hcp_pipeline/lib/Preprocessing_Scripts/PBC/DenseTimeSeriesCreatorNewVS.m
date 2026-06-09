function [allgreymattertcs] = DenseTimeSeriesCreatorNewVS(dir,subject,CommonFiles,InputName,results,subcorticalSTRING,FWHM,meshsize,factor,outlierdistance,lowerlimit)
%Perform parcel constrained smoothing of volumetric data and resample onto
%an atlas parcelation. 
    %FWHM = 2;
    sigma = FWHM / (2 * (sqrt(2 * log(2))));
    ThreeDDistance = sigma * 6; %99 of signal is within 3x sigma, dont consider anything outside of that. %For low sigmas this needs to be higher than 3 to avoid empty sets leading to nans.

    %ignore
    subcorticalCells = regexp(subcorticalSTRING, '\ ', 'split');
    CIFTILabelsLeft=['CIFTI_STRUCTURE_ACCUMBENS_LEFT CIFTI_STRUCTURE_AMYGDALA_LEFT CIFTI_STRUCTURE_CAUDATE_LEFT CIFTI_STRUCTURE_CEREBELLUM_LEFT CIFTI_STRUCTURE_HIPPOCAMPUS_LEFT CIFTI_STRUCTURE_PALLIDUM_LEFT CIFTI_STRUCTURE_PUTAMEN_LEFT CIFTI_STRUCTURE_THALAMUS_LEFT CIFTI_STRUCTURE_DIENCEPHALON_VENTRAL_LEFT'];
    CIFTILabelsRight=['CIFTI_STRUCTURE_ACCUMBENS_RIGHT CIFTI_STRUCTURE_AMYGDALA_RIGHT CIFTI_STRUCTURE_CAUDATE_RIGHT CIFTI_STRUCTURE_CEREBELLUM_RIGHT CIFTI_STRUCTURE_HIPPOCAMPUS_RIGHT CIFTI_STRUCTURE_PALLIDUM_RIGHT CIFTI_STRUCTURE_PUTAMEN_RIGHT CIFTI_STRUCTURE_THALAMUS_RIGHT CIFTI_STRUCTURE_DIENCEPHALON_VENTRAL_RIGHT'];
    CIFTILabelsLeft = regexp(CIFTILabelsLeft, '\ ', 'split');
    CIFTILabelsRight = regexp(CIFTILabelsRight, '\ ', 'split');
    Hemispheres = ['L';'R'];
    %/ignore
    
    %load in volumetric timeseries reshape to 2D array voxels X time
    timevol = niigzopenforceneuro([dir '/data/' InputName]);
    if timevol.hdr.dime.dim(5) < timevol.hdr.dime.dim(6)
        disp('dimension bug fixing')
        timevol.hdr.dime.dim(5) = timevol.hdr.dime.dim(6);
        timevol.hdr.dime.dim(6) = 1;
        timevol.hdr.dime.dim(1) = 4;
        niigzsave(timevol,[dir '/data/' InputName]);
    end
    smoothedtimevol = timevol;
    smoothedtimevol.img = single(zeros(size(timevol.img)));
    reshapetime = reshape(timevol.img, size(timevol.img, 1) * size(timevol.img, 2) * size(timevol.img, 3), size(timevol.img, 4));
    
    %load in smoothed cortical surface data
    for h = 1:length(Hemispheres(:,1))
        hemisphere = Hemispheres(h,:);
        %resultdir = [dir '/ForFreeSurfer/Results/' results '_Results'];    
 
        surface = gifti([dir '/ForFreeSurfer/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.midthickness.' meshsize 'k_fs_LR.coord.gii']);
        nodes = surface.vertices;

        seednodetcs = gifti([dir '/ForFreeSurfer/Results/' results '/' hemisphere '_SmoothedSurfaceTimeCourses.' meshsize 'k_fs_LR.gii']);
        seednodetcs = seednodetcs.cdata;
        
        switch hemisphere
            case 'L'
                leftsurfacetcs = seednodetcs';
                clear seednodetcs
            case 'R'
                rightsurfacetcs = seednodetcs';
                clear seednodetcs
        end
    end
    
    %load in and smooth subcortical volume data with parcel constrained
    %smoothing, resample to atlas parcellation
    for h = 1:length(Hemispheres(:,1)) %loop through hemispheres
        hemisphere = Hemispheres(h,:);
        subcorticaltcs = [];
        for s = 1:length(subcorticalCells) %loop through parcels (caret_command will do a single parcel at at time and use shell for this loop)
            subcortical = char(subcorticalCells{s}); %parcel filename
            File = niigzopenforceneuro([dir '/ForFreeSurfer/ROIs/' hemisphere '_' subcortical]); %load individual ("ROI") parcel
            %ROI{s} = File.img; %use as below if not resampling to atlas
            ROIInd{s} = find(File.img == 1); %list flat indexes of individual parcel inside reshaped timeseries
            ROILInd{s} = File.img == 1; %individual parcel logical
            ROItc{s} = single(reshapetime(ROILInd{s}, :)'); %mask time courses with individual parcel logical (only consider data inside parcel in subsequent operations)
            [I J K] = ind2sub(size(File.img),ROIInd{s}); %get individual parcel IJKs
            %ROICoordsIJK{s} = [I J K]; %use as below if not resampling to
            %atlas
            X = (I * File.hdr.dime.pixdim(2)) + File.hdr.hist.srow_x(4); %Convert IJK to XYZ using sform
            Y = (J * File.hdr.dime.pixdim(3)) + File.hdr.hist.srow_y(4); %"
            Z = (K * File.hdr.dime.pixdim(4)) + File.hdr.hist.srow_z(4); %"
            ROICoordsXYZ{s} = [X Y Z]; %save individual parcel XYZ for later
            clear I J K X Y Z 
            
            stdROItc{s} = std(ROItc{s},[],1);
            meanROItc{s} = mean(ROItc{s},1);
            covROItc{s} = stdROItc{s} ./ meanROItc{s};
            covROItc{s}(isnan(covROItc{s})) = 0;
            
            AtlasFile = niigzopenforceneuro([CommonFiles '/ROIs/' hemisphere '_' subcortical]); %load atlas ("Atlas") parcel
            Atlas{s} = AtlasFile.img; %save matrix for writing out volume later
            AtlasInd{s} = find(AtlasFile.img == 1); %list flat indexes of atlas parcel inside reshaped timeseries
            AtlasLInd{s} = AtlasFile.img == 1; %atlas parcel logical
            [I J K] = ind2sub(size(File.img),AtlasInd{s}); %get atlas parcel IJKs
            AtlasCoordsIJK{s} = [I J K]; %save atlas parcel IJKs for later (CIFTI header)
            X = (I * AtlasFile.hdr.dime.pixdim(2)) + AtlasFile.hdr.hist.srow_x(4); %Convert IJK to XYZ using sform
            Y = (J * AtlasFile.hdr.dime.pixdim(3)) + AtlasFile.hdr.hist.srow_y(4); %"
            Z = (K * AtlasFile.hdr.dime.pixdim(4)) + AtlasFile.hdr.hist.srow_z(4); %"
            AtlasCoordsXYZ{s} = [X Y Z]; %save atlas parcel XYZ for later
            clear I J K X Y Z 
            Atlasstc{s} = zeros(size(ROItc{s},1),length(AtlasInd{s})); %preallocate for resampled (smoothed) data, use ROIInd{s} if not resqampling for AtlasInd{s}
            
            for i = 1:length(AtlasCoordsXYZ{s}) %loop through atlas parcel voxels, use ROICoordsXYZ{s} if not resampling
                displacement = zeros(length(ROICoordsXYZ{s}),3); %preallocate array
                displacement(:, 1) = ROICoordsXYZ{s}(:, 1) - AtlasCoordsXYZ{s}(i, 1); %calculate 3D distance between atlas parcel voxel and all individual parcel voxels, ROICoordsXYZ{s} if not resampling
                displacement(:, 2) = ROICoordsXYZ{s}(:, 2) - AtlasCoordsXYZ{s}(i, 2); %"
                displacement(:, 3) = ROICoordsXYZ{s}(:, 3) - AtlasCoordsXYZ{s}(i, 3); %"
                distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);  %"
                
                covsVoxInd = find(distance < outlierdistance);
                covs = covROItc{s}(covsVoxInd);
                covsmean = mean(covs);
                covsstd = std(covs);
                upperlimit = covsmean + (covsstd * factor);
                %lowerlimit = lowerlimit;
                
                CloseVoxInd = find(distance < ThreeDDistance); %select only voxels with 3 sigmas (see note above)

                covss = covROItc{s}(CloseVoxInd);
                stdss = stdROItc{s}(CloseVoxInd);
                NotTooLowVoxInd = stdss > lowerlimit;
                NotTooHighVoxInd = covss < upperlimit;
                GoodVoxInd = NotTooLowVoxInd & NotTooHighVoxInd;

                
                distancevals = distance(CloseVoxInd(GoodVoxInd)); %select their distance values
                weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2)); %calulate voxel weights using the Gaussian function
                columns = ROItc{s}(:, CloseVoxInd(GoodVoxInd)); %select voxel timecourses
                weightedcolumn = (columns * weights); %weight timecourses (note this is a matrix multiply and results in a single column output)
                Atlasstc{s}(:,i) = single(weightedcolumn / sum(weights)); %divide by sum of weights, ends as ROIstc{s} if not resampling
                if sum(isnan(Atlasstc{s}(:,i))) > 0
                    two = 1 + 1;
                end
            end
            Atlasstc{s}(isnan(Atlasstc{s})) = 0;
            %Save Smoothed Time Courses
            numframes = timevol.hdr.dime.dim(5);
            for i = 1:numframes %process one frame at a time
                Atlas{s}(AtlasLInd{s}) = Atlasstc{s}(i,:); %reshape 2D matrix back into 3D matrix (caret_command saves 4D output after this step)
                smoothedtimevol.img(:,:,:,i) = smoothedtimevol.img(:,:,:,i) + Atlas{s}; %ignore rest
            end
            subcorticaltcs = [subcorticaltcs Atlasstc{s}]; 
        end
        switch hemisphere
            case 'L'
                leftsubcorticaltcs = subcorticaltcs';
                leftsubcorticallength = length(leftsubcorticaltcs);
                LeftAtlas = Atlas;
                LeftAtlasInd = AtlasInd;
                LeftAtlasLInd = AtlasLInd;
                LeftAtlasCoordsIJK = AtlasCoordsIJK;
               
                clear subcorticaltcs
            case 'R'
                rightsubcorticaltcs = subcorticaltcs';
                rightsubcorticallength = length(rightsubcorticaltcs);
                RightAtlas = Atlas;
                RightAtlasInd = AtlasInd;
                RightAtlasLInd = AtlasLInd;
                RightAtlasCoordsIJK = AtlasCoordsIJK;

                clear subcorticaltcs
        end
    end
    niigzsave(smoothedtimevol,[dir '/data/' InputName '_Subcortical_Smoothed_' num2str(sigma) 'sigma']);
    allgreymattertcs = single([leftsurfacetcs' leftsubcorticaltcs' rightsurfacetcs' rightsubcorticaltcs']');
    save(gifti(allgreymattertcs),[dir '/ForFreeSurfer/Results/' results '_tcs'],'ExternalFileBinary');
    save([dir '/ForFreeSurfer/Results/' results '_tcs'],'allgreymattertcs')
    
    save([dir '/ForFreeSurfer/Results/' results '_dims'],'nodes','leftsubcorticallength','rightsubcorticallength','LeftAtlasInd','RightAtlasInd','LeftAtlasLInd','RightAtlasLInd','LeftAtlasCoordsIJK','RightAtlasCoordsIJK','CIFTILabelsLeft','CIFTILabelsRight','AtlasFile','subcorticalCells')

    count = 0;
    fid = fopen([dir '/ForFreeSurfer/Results/' results '_tcs.txt'],'w');
    STRING='<CIFTI Version="1.0"';
    fprintf(fid,'%s\n',STRING);
    STRING='    NumberOfMatrices="1">';
    fprintf(fid,'%s\n',STRING);
    STRING='    <Matrix>';
    fprintf(fid,'%s\n',STRING);
    STRING=['        <Volume VolumeDimensions="' num2str(smoothedtimevol.hdr.dime.dim(2)) ',' num2str(smoothedtimevol.hdr.dime.dim(3)) ',' num2str(smoothedtimevol.hdr.dime.dim(4)) '">'];
    fprintf(fid,'%s\n',STRING);
    STRING='                <TransformationMatrixVoxelIndicesIJKtoXYZ';
    fprintf(fid,'%s\n',STRING);
    STRING='                    DataSpace="NIFTI_XFORM_SCANNER_ANAT"';
    fprintf(fid,'%s\n',STRING);
    STRING='                    TransformedSpace="NIFTI_XFORM_MNI_152"';
    fprintf(fid,'%s\n',STRING);
    STRING='                    UnitsXYZ="NIFTI_UNITS_MM">';
    fprintf(fid,'%s\n',STRING);
    STRING='                    ';
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(smoothedtimevol.hdr.hist.srow_x(1)) '  ' num2str(smoothedtimevol.hdr.hist.srow_x(2)) '  ' num2str(smoothedtimevol.hdr.hist.srow_x(3)) '  ' num2str(smoothedtimevol.hdr.hist.srow_x(4))];
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(smoothedtimevol.hdr.hist.srow_y(1)) '  ' num2str(smoothedtimevol.hdr.hist.srow_y(2)) '  ' num2str(smoothedtimevol.hdr.hist.srow_y(3)) '  ' num2str(smoothedtimevol.hdr.hist.srow_y(4))];
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(smoothedtimevol.hdr.hist.srow_z(1)) '  ' num2str(smoothedtimevol.hdr.hist.srow_z(2)) '  ' num2str(smoothedtimevol.hdr.hist.srow_z(3)) '  ' num2str(smoothedtimevol.hdr.hist.srow_z(4))];
    fprintf(fid,'%s\n',STRING);
    STRING=['                    ' num2str(0) '  ' num2str(0) '  ' num2str(0) '  ' num2str(1)];
    fprintf(fid,'%s\n',STRING);
    STRING='                    ';
    fprintf(fid,'%s\n',STRING);
    STRING='                </TransformationMatrixVoxelIndicesIJKtoXYZ>';
    fprintf(fid,'%s\n',STRING);
    STRING='        </Volume>';
    fprintf(fid,'%s\n',STRING);
    STRING='        <MatrixIndicesMap AppliesToMatrixDimension="0"';
    fprintf(fid,'%s\n',STRING);
    STRING='            IndicesMapToDataType="CIFTI_INDEX_TYPE_BRAIN_MODELS">';
    fprintf(fid,'%s\n',STRING);
    STRING=['            <BrainModel IndexOffset="' num2str(count) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING=['                IndexCount="' num2str(length(nodes)) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING='                ModelType="CIFTI_MODEL_TYPE_SURFACE"';
    fprintf(fid,'%s\n',STRING);
    STRING='                BrainStructure="CIFTI_STRUCTURE_CORTEX_LEFT"';
    fprintf(fid,'%s\n',STRING);
    STRING=['                SurfaceNumberOfNodes="' num2str(length(nodes)) '">'];
    fprintf(fid,'%s\n',STRING);
    STRING='           </BrainModel>';
    fprintf(fid,'%s\n',STRING);
    count = count + length(nodes);
    for s = 1:length(subcorticalCells)
        STRING=['           <BrainModel IndexOffset="' num2str(count) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING=['                IndexCount="' num2str(length(LeftAtlasCoordsIJK{s})) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING='                ModelType="CIFTI_MODEL_TYPE_VOXELS"';
        fprintf(fid,'%s\n',STRING);
        STRING=['                BrainStructure="' char(CIFTILabelsLeft{s}) '">'];
        fprintf(fid,'%s\n',STRING);
        STRING='                <VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        for i = 1:length(LeftAtlasCoordsIJK{s})
            STRING=['                    ' num2str(LeftAtlasCoordsIJK{s}(i,1)-1) '	' num2str(LeftAtlasCoordsIJK{s}(i,2)-1) '	' num2str(LeftAtlasCoordsIJK{s}(i,3)-1)];
            fprintf(fid,'%s\n',STRING);
        end
        STRING='                </VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        STRING='           </BrainModel>';
        fprintf(fid,'%s\n',STRING);
        count = count + length(LeftAtlasCoordsIJK{s});
    end
    STRING=['            <BrainModel IndexOffset="' num2str(count) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING=['                IndexCount="' num2str(length(nodes)) '"'];
    fprintf(fid,'%s\n',STRING);
    STRING='                ModelType="CIFTI_MODEL_TYPE_SURFACE"';
    fprintf(fid,'%s\n',STRING);
    STRING='                BrainStructure="CIFTI_STRUCTURE_CORTEX_RIGHT"';
    fprintf(fid,'%s\n',STRING);
    STRING=['                SurfaceNumberOfNodes="' num2str(length(nodes)) '">'];
    fprintf(fid,'%s\n',STRING);
    STRING='           </BrainModel>';
    fprintf(fid,'%s\n',STRING);
    count = count + length(nodes);
    for s = 1:length(subcorticalCells)
        STRING=['           <BrainModel IndexOffset="' num2str(count) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING=['                IndexCount="' num2str(length(RightAtlasCoordsIJK{s})) '"'];
        fprintf(fid,'%s\n',STRING);
        STRING='                ModelType="CIFTI_MODEL_TYPE_VOXELS"';
        fprintf(fid,'%s\n',STRING);
        STRING=['                BrainStructure="' char(CIFTILabelsRight{s}) '">'];
        fprintf(fid,'%s\n',STRING);
        STRING='                <VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        for i = 1:length(RightAtlasCoordsIJK{s})
            STRING=['                    ' num2str(RightAtlasCoordsIJK{s}(i,1)-1) '	' num2str(RightAtlasCoordsIJK{s}(i,2)-1) '	' num2str(RightAtlasCoordsIJK{s}(i,3)-1)];
            fprintf(fid,'%s\n',STRING);
        end
        STRING='               </VoxelIndicesIJK>';
        fprintf(fid,'%s\n',STRING);
        STRING='            </BrainModel>';
        fprintf(fid,'%s\n',STRING);
        count = count + length(RightAtlasCoordsIJK{s});
    end
    STRING='        </MatrixIndicesMap>';
    fprintf(fid,'%s\n',STRING);
    STRING='        <MatrixIndicesMap AppliesToMatrixDimension="1"';
    fprintf(fid,'%s\n',STRING);
    STRING='            IndicesMapToDataType="CIFTI_INDEX_TYPE_TIME_POINTS"';
    fprintf(fid,'%s\n',STRING);
    STRING='            TimeStep="0.84"';
    fprintf(fid,'%s\n',STRING);
    STRING='            TimeStepUnits="NIFTI_UNITS_SEC">';
    fprintf(fid,'%s\n',STRING);
    STRING='        </MatrixIndicesMap>';
    fprintf(fid,'%s\n',STRING);
    STRING='    </Matrix>';
    fprintf(fid,'%s\n',STRING);
    STRING='</CIFTI>';
    fprintf(fid,'%s\n',STRING);
    fclose(fid);
    unix(['/media/hippocampus/caret6_distribution/caret6/bin_linux64/caret6_command -gifti-to-cifti ' dir '/ForFreeSurfer/Results/' results '_tcs.gii ' dir '/ForFreeSurfer/Results/' results '_tcs.dtseries.nii NIFTI_INTENT_CONNECTIVITY_DENSE_TIME -cifti-header ' dir '/ForFreeSurfer/Results/' results '_tcs.txt'])
    %Dimensions = [length(nodes) leftsubcorticallength length(nodes) rightsubcorticallength];
    %save([dir '/ForFreeSurfer/Results/' results '_dims'],'Dimensions')
end
        
        