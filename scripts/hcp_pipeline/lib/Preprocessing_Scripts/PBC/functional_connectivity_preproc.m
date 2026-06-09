function [zmat] = functional_connectivity_preproc(dir,hemispheresSTRING,subject,CommonFiles,InputName,results,subcorticalSTRING,FWHM,MeshSize)
%Generate functional connectivity maps for all grey matter voxels
    sigma = FWHM / (2 * (sqrt(2 * log(2))));
    ThreeDDistance = sigma * 3;
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
       
    Hemispheres = ['L';'R'];
    
    timevol = niigzopen([dir '/data/' InputName '_nonlin']);
    smoothedtimevol = timevol;
    smoothedtimevol.img = single(zeros(size(timevol.img)));
    reshapetime = reshape(timevol.img, size(timevol.img, 1) * size(timevol.img, 2) * size(timevol.img, 3), size(timevol.img, 4));
    
    numframes = timevol.hdr.dime.dim(5);
    %load in smoothed cortical surface data
    for h = 1:length(Hemispheres(:,1))
        hemisphere = Hemispheres(h,:);
        resultdir = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results'];    
 
        surface = gifti([dir '/ForFreeSurfer/fsaverage_LR' MeshSize 'k/' subject '.' hemisphere '.midthickness.' MeshSize 'k_fs_LR.coord.gii']);
        nodes = surface.vertices;

        seednodetcs = single(zeros(length(nodes),numframes));
        for i = 0:numframes-1
            seednodetcsf = gifti([resultdir '/SurfaceTimeCourses/sVol' zeropadstring(i,4) '.' MeshSize 'k_fs_LR.metric']);
            seednodetcs(:,i+1) = single(seednodetcsf.cdata);
        end
        switch hemisphere
            case 'L'
                leftsurfacetcs = seednodetcs';
                clear seednodetcs
            case 'R'
                rightsurfacetcs = seednodetcs';
                clear seednodetcs
        end
    end
    
    subcorticalCells = regexp(subcorticalSTRING, '\ ', 'split');
    %load in and smooth subcortical volume data
    for h = 1:length(Hemispheres(:,1))
        hemisphere = Hemispheres(h,:);
        subcorticaltcs = [];
        for s = 1:length(subcorticalCells)
            subcortical = char(subcorticalCells{s});
            File = niigzopen([dir '/ForFreeSurfer/ROIs/' hemisphere '_' subcortical]);
            ROI{s} = File.img;
            ROIInd{s} = find(File.img == 1);
            ROILInd{s} = File.img == 1;
            ROItc{s} = single(reshapetime(ROILInd{s}, :)');
            [I J K] = ind2sub(size(File.img),ROIInd{s});
            ROICoordsIJK = [I J K];
            X = (I * File.hdr.dime.pixdim(2)) + File.hdr.hist.srow_x(4);
            Y = (J * File.hdr.dime.pixdim(3)) + File.hdr.hist.srow_y(4);
            Z = (K * File.hdr.dime.pixdim(4)) + File.hdr.hist.srow_z(4);
            ROICoordsXYZ{s} = [X Y Z];
            clear I J K X Y Z 
            %ROIstc{s} = zeros(size(ROItc{s}));
            
            AtlasFile = niigzopen([CommonFiles '/ROIs/' hemisphere '_' subcortical]);
            Atlas{s} = AtlasFile.img;
            AtlasInd{s} = find(AtlasFile.img == 1);
            AtlasLInd{s} = AtlasFile.img == 1;
            [I J K] = ind2sub(size(File.img),AtlasInd{s});
            AtlasCoordsIJK = [I J K];
            X = (I * AtlasFile.hdr.dime.pixdim(2)) + AtlasFile.hdr.hist.srow_x(4);
            Y = (J * AtlasFile.hdr.dime.pixdim(3)) + AtlasFile.hdr.hist.srow_y(4);
            Z = (K * AtlasFile.hdr.dime.pixdim(4)) + AtlasFile.hdr.hist.srow_z(4);
            AtlasCoordsXYZ{s} = [X Y Z];
            clear I J K X Y Z 
            Atlasstc{s} = zeros(size(ROItc{s},1),length(AtlasInd{s}));
            
            %for i = 1:length(ROICoordsXYZ{s})
                %displacement = zeros(length(ROICoordsXYZ{s}),3);
                %displacement(:, 1) = ROICoordsXYZ{s}(:, 1) - ROICoordsXYZ{s}(i, 1);
                %displacement(:, 2) = ROICoordsXYZ{s}(:, 2) - ROICoordsXYZ{s}(i, 2);
                %displacement(:, 3) = ROICoordsXYZ{s}(:, 3) - ROICoordsXYZ{s}(i, 3);
                %distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
                %CloseVoxInd = find(distance < ThreeDDistance);
                %distancevals = distance(CloseVoxInd);
                %weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                %columns = ROItc{s}(:, CloseVoxInd);
                %weightedcolumns = (columns * weights);
                %ROIstc{s}(:,i) = single(weightedcolumns / sum(weights));
            %end

            for i = 1:length(AtlasCoordsXYZ{s})
                displacement = zeros(length(ROICoordsXYZ{s}),3);
                displacement(:, 1) = ROICoordsXYZ{s}(:, 1) - AtlasCoordsXYZ{s}(i, 1);
                displacement(:, 2) = ROICoordsXYZ{s}(:, 2) - AtlasCoordsXYZ{s}(i, 2);
                displacement(:, 3) = ROICoordsXYZ{s}(:, 3) - AtlasCoordsXYZ{s}(i, 3);
                distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
                CloseVoxInd = find(distance < ThreeDDistance);
                distancevals = distance(CloseVoxInd);
                weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                columns = ROItc{s}(:, CloseVoxInd);
                weightedcolumns = (columns * weights);
                Atlasstc{s}(:,i) = single(weightedcolumns / sum(weights));
            end
            
            %Save Smoothed Time Courses
            for i = 1:numframes
                Atlas{s}(AtlasLInd{s}) = Atlasstc{s}(i,:);
                smoothedtimevol.img(:,:,:,i) = smoothedtimevol.img(:,:,:,i) + Atlas{s};
            end
            subcorticaltcs = [subcorticaltcs Atlasstc{s}];
        end
        switch hemisphere
            case 'L'
                leftsubcorticaltcs = subcorticaltcs;
                leftsubcorticallength = length(leftsubcorticaltcs);
                %LeftROI = ROI;
                %LeftROIInd = ROIInd;
                %LeftROILInd = ROILInd;
                %LeftROICoordsIJK = ROICoordsIJK;
                LeftAtlas = Atlas;
                LeftAtlasInd = AtlasInd;
                LeftAtlasLInd = AtlasLInd;
                LeftAtlasCoordsIJK = AtlasCoordsIJK;
               
                clear subcorticaltcs
            case 'R'
                rightsubcorticaltcs = subcorticaltcs;
                rightsubcorticallength = length(rightsubcorticaltcs);
                %RightROI = ROI;
                %RightROIInd = ROIInd;
                %RightROILInd = ROILInd;
                %RightROICoordsIJK = ROICoordsIJK;
                RightAtlas = Atlas;
                RightAtlasInd = AtlasInd;
                RightAtlasLInd = AtlasLInd;
                RightAtlasCoordsIJK = AtlasCoordsIJK;

                clear subcorticaltcs
        end
    end
    niigzsave(smoothedtimevol,[dir '/data/' InputName '_Subcortical_Smoothed_' num2str(FWHM) 'FWHM_nonlin']);
    %combine timecourses and run functional connectivity
    allgreymattertcs = single([leftsurfacetcs leftsubcorticaltcs rightsurfacetcs rightsubcorticaltcs]);
    clear leftsurfacetcs rightsurfacetcs leftsubcorticaltcs rightsubcorticaltcs reshapetime timevol smoothedtimevol ROIstc ROItc
    save([dir '/ForFreeSurfer/Results/' results '_tcs'],'allgreymattertcs')
    Dimensions = [length(nodes) leftsubcorticallength length(nodes) rightsubcorticallength];
    save([dir '/ForFreeSurfer/Results/' results '_dims'],'Dimensions')
end
        
        