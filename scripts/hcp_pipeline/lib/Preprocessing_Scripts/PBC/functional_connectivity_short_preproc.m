function [zmat] = functional_connectivity_short_preproc(dir,hemispheresSTRING,subject,InputName,results,subcorticalSTRING,FWHM,MeshSize)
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
    
    timevol = niigzopen([dir '/data/' InputName]);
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
                giftimetricsave(gifti(std(leftsurfacetcs)'),[dir '/ForFreeSurfer/fsaverage_LR' MeshSize 'k/' subject '.' hemisphere '.fcMRIstd.' MeshSize 'k_fs_LR.metric'],[ subject '.' hemisphere '.fcMRIstd']);
                clear seednodetcs
            case 'R'
                rightsurfacetcs = seednodetcs';
                giftimetricsave(gifti(std(rightsurfacetcs)'),[dir '/ForFreeSurfer/fsaverage_LR' MeshSize 'k/' subject '.' hemisphere '.fcMRIstd.' MeshSize 'k_fs_LR.metric'],[ subject '.' hemisphere '.fcMRIstd']);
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
            X = (I * File.hdr.dime.pixdim(2)) + File.hdr.hist.srow_x(4);
            Y = (J * File.hdr.dime.pixdim(3)) + File.hdr.hist.srow_y(4);
            Z = (K * File.hdr.dime.pixdim(4)) + File.hdr.hist.srow_z(4);
            ROICoords{s} = [X Y Z];
            ROIstc{s} = zeros(size(ROItc{s}));
            for i = 1:length(ROICoords{s})
                displacement = zeros(length(ROICoords{s}),3);
                displacement(:, 1) = ROICoords{s}(:, 1) - ROICoords{s}(i, 1);
                displacement(:, 2) = ROICoords{s}(:, 2) - ROICoords{s}(i, 2);
                displacement(:, 3) = ROICoords{s}(:, 3) - ROICoords{s}(i, 3);
                distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
                CloseVoxInd = find(distance < ThreeDDistance);
                distancevals = distance(CloseVoxInd);
                weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                columns = ROItc{s}(:, CloseVoxInd);
                weightedcolumns = (columns * weights);
                ROIstc{s}(:,i) = single(weightedcolumns / sum(weights));
            end
            for i = 1:length(ROICoords{s})
                if sum(abs(ROIstc{s}(:,i))) == 0
                    ROIstc{s}(:,i) = mean(ROIstc{s},2);
                end
            end
            ROICoords{s} = [I J K];
            %Save Smoothed Time Courses
            for i = 1:numframes
                ROI{s}(ROILInd{s}) = ROIstc{s}(i,:);
                smoothedtimevol.img(:,:,:,i) = smoothedtimevol.img(:,:,:,i) + ROI{s};
            end
            subcorticaltcs = [subcorticaltcs ROIstc{s}];
        end
        switch hemisphere
            case 'L'
                leftsubcorticaltcs = subcorticaltcs;
                leftsubcorticallength = length(leftsubcorticaltcs);
                LeftROI = ROI;
                LeftROIInd = ROIInd;
                LeftROILInd = ROILInd;
                LeftROICoords = ROICoords;
                clear subcorticaltcs
            case 'R'
                rightsubcorticaltcs = subcorticaltcs;
                rightsubcorticallength = length(rightsubcorticaltcs);
                RightROI = ROI;
                RightROIInd = ROIInd;
                RightROILInd = ROILInd;
                RightROICoords = ROICoords;
                clear subcorticaltcs
        end
    end
    niigzsave(smoothedtimevol,[dir '/data/' InputName '_Subcortical_Smoothed_' num2str(FWHM) 'FWHM']);
    %combine timecourses and run functional connectivity
    allgreymattertcs = single([leftsurfacetcs leftsubcorticaltcs rightsurfacetcs rightsubcorticaltcs]);
    clear leftsurfacetcs rightsurfacetcs leftsubcorticaltcs rightsubcorticaltcs reshapetime timevol smoothedtimevol ROIstc ROItc
    save([dir '/ForFreeSurfer/Results/' results '_tcs'],'allgreymattertcs')
    Dimensions = [length(nodes) leftsubcorticallength length(nodes) rightsubcorticallength];
    save([dir '/ForFreeSurfer/Results/' results '_dims'],'Dimensions')
end
        
        