function [zmat] = functional_connectivity_all_greymatter_special(dir,hemispheresSTRING,subject,InputName,results,subcorticalSTRING,FWHM,MeshSize)
%Generate functional connectivity maps for all grey matter voxels
%THIS FILE DOES NO SMOOTHING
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
   
    if matlabpool('size') == 0  
        matlabpool open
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
            if i <= 9
                ZEROES = '000';
            elseif i >= 10 && i <= 99
                ZEROES = '00';
            elseif i >= 100 && i <= 999
                ZEROES = '0';
            elseif i >= 1000
                ZEROES = '';
            end
            seednodetcsf = gifti([resultdir '/SurfaceTimeCourses/sVol' ZEROES num2str(i) '.' MeshSize 'k_fs_LR.metric']);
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
            ROICoords{s} = [I J K];
            ROIstc{s} = ROItc{s}; %Reset Timecourses to unsmoothed values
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
    tic
    rhomat = single(corrcoef(allgreymattertcs));
    toc
    clear allgreymattertcs
    tic
    %Z transform data
    zmat = FisherTransform(rhomat);
    toc
    save([dir '/ForFreeSurfer/Results/' results],'zmat')
    clear rhomat
    %Save Functional Connectivity Data Left Surface and Correlate
    %Connectivity Patterns
    fcs = zmat(:,1:length(nodes));
    rhomat = corrcoef(fcs);
    fcsLS = fcs(1:length(nodes),1:length(nodes));
    fcsRS = fcs(length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes),1:length(nodes));
    fcsLSub = fcs(length(nodes) + 1:length(nodes) + leftsubcorticallength,1:length(nodes));
    fcsRSub = fcs(length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength,1:length(nodes));

    File.img = single(zeros(size(File.img)));
    parfor i=1:length(nodes)
            if i <= 9
                ZEROESII = '0000';
            elseif i >= 10 && i <= 99
                ZEROESII = '000';
            elseif i >= 100 && i <= 999
                ZEROESII = '00';
            elseif i >= 1000 && i <= 9999
                ZEROESII = '0';
            elseif i >= 10000
                ZEROESII = '';
            end

        giftimetricsave(gifti(fcsLS(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/L_Metrics/' ZEROESII num2str(i) '_' MeshSize 'k_fs_LR'],['L_' num2str(i)]);
        giftimetricsave(gifti(fcsRS(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/R_Metrics/' ZEROESII num2str(i) '_' MeshSize 'k_fs_LR'],['R_' num2str(i)]); 
        giftimetricsave(gifti(rhomat(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/CorrMetrics/' ZEROESII num2str(i) '_' MeshSize 'k_fs_LR'],[num2str(i)]);        
        NewFile = File;
        L=0;
        R=0;
        for s = 1:length(subcorticalCells)
            TempFile = File;
            TempFile.img(LeftROILInd{s}) = fcsLSub(L+1:length(LeftROIInd{s})+L,i);
            NewFile.img = NewFile.img + TempFile.img;
            L=L+length(LeftROIInd{s});
            TempFile = File;
            TempFile.img(RightROILInd{s}) = fcsRSub(R+1:length(RightROIInd{s})+R,i);
            NewFile.img = NewFile.img + TempFile.img;
            R=R+length(RightROIInd{s});            
        end
        niigzsave(NewFile,[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/Voxels/' ZEROESII num2str(i)]);
    end
    %Save Functional Connectivity Data Right Surface and Correlate
    %Connectivity Patterns
    fcs = zmat(:,length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes));
    rhomat = corrcoef(fcs);
    fcsLS = fcs(1:length(nodes),1:length(nodes));
    fcsRS = fcs(length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes),1:length(nodes));
    fcsLSub = fcs(length(nodes) + 1:length(nodes) + leftsubcorticallength,1:length(nodes));
    fcsRSub = fcs(length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength,1:length(nodes));

    File.img = single(zeros(size(File.img)));
    parfor i=1:length(nodes)
            if i <= 9
                ZEROESIII = '0000';
            elseif i >= 10 && i <= 99
                ZEROESIII = '000';
            elseif i >= 100 && i <= 999
                ZEROESIII = '00';
            elseif i >= 1000 && i <= 9999
                ZEROESIII = '0';
            elseif i >= 10000
                ZEROESIII = '';
            end

        giftimetricsave(gifti(fcsLS(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/L_Metrics/' ZEROESIII num2str(i) '_' MeshSize 'k_fs_LR'],['L_' num2str(i)]);
        giftimetricsave(gifti(fcsRS(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/R_Metrics/' ZEROESIII num2str(i) '_' MeshSize 'k_fs_LR'],['R_' num2str(i)]); 
        giftimetricsave(gifti(rhomat(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/CorrMetrics/' ZEROESIII num2str(i) '_' MeshSize 'k_fs_LR'],[num2str(i)]);
        
        NewFile = File;
        L=0;
        R=0;
        for s = 1:length(subcorticalCells)
            TempFile = File;
            TempFile.img(LeftROILInd{s}) = fcsLSub(L+1:length(LeftROIInd{s})+L,i);
            NewFile.img = NewFile.img + TempFile.img;
            L=L+length(LeftROIInd{s});
            TempFile = File;
            TempFile.img(RightROILInd{s}) = fcsRSub(R+1:length(RightROIInd{s})+R,i);
            NewFile.img = NewFile.img + TempFile.img;
            R=R+length(RightROIInd{s});            
        end
        niigzsave(NewFile,[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/Voxels/' ZEROESIII num2str(i)]);
    end
    %Save Functional Connectivtiy Data Left Subcortical Structures and
    %Correlate Connectivity Patterns
    fcs = zmat(:,length(nodes) + 1:length(nodes) + leftsubcorticallength);
    T=0;
    for S = 1:length(subcorticalCells)
       structure = fcs(:,T+1:length(LeftROIInd{S})+T);
       subcortical = char(subcorticalCells{S});
       T=T+length(LeftROIInd{S});
       rhomat = corrcoef(structure);
       structureLS = structure(1:length(nodes),1:length(LeftROIInd{S}));
       structureRS = structure(length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes),1:length(LeftROIInd{S}));
       structureLSub = structure(length(nodes) + 1:length(nodes) + leftsubcorticallength,1:length(LeftROIInd{S}));
       structureRSub = structure(length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength,1:length(LeftROIInd{S}));
       File.img = single(zeros(size(File.img)));
       parfor i=1:length(LeftROIInd{S})
            giftimetricsave(gifti(structureLS(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/' subcortical '/L_Metrics/' num2str(LeftROICoords{S}(i,1)-1) '_' num2str(LeftROICoords{S}(i,2)-1) '_' num2str(LeftROICoords{S}(i,3)-1) '_' MeshSize 'k_fs_LR'],['L_' num2str(LeftROICoords{S}(i,1)-1) '_' num2str(LeftROICoords{S}(i,2)-1) '_' num2str(LeftROICoords{S}(i,3)-1)]);
            giftimetricsave(gifti(structureRS(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/' subcortical '/R_Metrics/' num2str(LeftROICoords{S}(i,1)-1) '_' num2str(LeftROICoords{S}(i,2)-1) '_' num2str(LeftROICoords{S}(i,3)-1) '_' MeshSize 'k_fs_LR'],['R_' num2str(LeftROICoords{S}(i,1)-1) '_' num2str(LeftROICoords{S}(i,2)-1) '_' num2str(LeftROICoords{S}(i,3)-1)]); 
            NewFile = File;
            L=0;
            R=0;
            for s = 1:length(subcorticalCells)
                TempFile = File;
                TempFile.img(LeftROILInd{s}) = structureLSub(L+1:length(LeftROIInd{s})+L,i);
                NewFile.img = NewFile.img + TempFile.img;
                L=L+length(LeftROIInd{s});
                TempFile = File;
                TempFile.img(RightROILInd{s}) = structureRSub(R+1:length(RightROIInd{s})+R,i);
                NewFile.img = NewFile.img + TempFile.img;
                R=R+length(RightROIInd{s});            
            end
            niigzsave(NewFile,[dir '/ForFreeSurfer/Results/L_' results '_Results/' subcortical '/Voxels/' num2str(LeftROICoords{S}(i,1)-1) '_' num2str(LeftROICoords{S}(i,2)-1) '_' num2str(LeftROICoords{S}(i,3)-1)]);
            
            NewFile = File;
            TempFile = File;
            TempFile.img(LeftROILInd{S}) = rhomat(1:length(LeftROIInd{S}),i);
            NewFile.img = NewFile.img + TempFile.img;
            niigzsave(NewFile,[dir '/ForFreeSurfer/Results/L_' results '_Results/' subcortical '/CorrVoxels/' num2str(LeftROICoords{S}(i,1)-1) '_' num2str(LeftROICoords{S}(i,2)-1) '_' num2str(LeftROICoords{S}(i,3)-1)]);
       end
    end
    %Save Functional Connectivtiy Data Right Subcortical Structures and
    %Correlate Connectivity Patterns
    fcs = zmat(:,length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength); 
    T=0;
    for S = 1:length(subcorticalCells)
       structure = fcs(:,T+1:length(RightROIInd{S})+T);
       subcortical = char(subcorticalCells{S});
       T=T+length(RightROIInd{S});
       rhomat = corrcoef(structure);
       structureLS = structure(1:length(nodes),1:length(RightROIInd{S}));
       structureRS = structure(length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes),1:length(RightROIInd{S}));
       structureLSub = structure(length(nodes) + 1:length(nodes) + leftsubcorticallength,1:length(RightROIInd{S}));
       structureRSub = structure(length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength,1:length(RightROIInd{S}));
       File.img = single(zeros(size(File.img)));
       parfor i=1:length(RightROIInd{S})
            giftimetricsave(gifti(structureLS(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/' subcortical '/L_Metrics/' num2str(RightROICoords{S}(i,1)-1) '_' num2str(RightROICoords{S}(i,2)-1) '_' num2str(RightROICoords{S}(i,3)-1) '_' MeshSize 'k_fs_LR'],['L_' num2str(RightROICoords{S}(i,1)-1) '_' num2str(RightROICoords{S}(i,2)-1) '_' num2str(RightROICoords{S}(i,3)-1)]);
            giftimetricsave(gifti(structureRS(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/' subcortical '/R_Metrics/' num2str(RightROICoords{S}(i,1)-1) '_' num2str(RightROICoords{S}(i,2)-1) '_' num2str(RightROICoords{S}(i,3)-1) '_' MeshSize 'k_fs_LR'],['R_' num2str(RightROICoords{S}(i,1)-1) '_' num2str(RightROICoords{S}(i,2)-1) '_' num2str(RightROICoords{S}(i,3)-1)]); 
            NewFile = File;
            L=0;
            R=0;
            for s = 1:length(subcorticalCells)
                TempFile = File;
                TempFile.img(LeftROILInd{s}) = structureLSub(L+1:length(LeftROIInd{s})+L,i);
                NewFile.img = NewFile.img + TempFile.img;
                L=L+length(LeftROIInd{s});
                TempFile = File;
                TempFile.img(RightROILInd{s}) = structureRSub(R+1:length(RightROIInd{s})+R,i);
                NewFile.img = NewFile.img + TempFile.img;
                R=R+length(RightROIInd{s});            
            end
            niigzsave(NewFile,[dir '/ForFreeSurfer/Results/R_' results '_Results/' subcortical '/Voxels/' num2str(RightROICoords{S}(i,1)-1) '_' num2str(RightROICoords{S}(i,2)-1) '_' num2str(RightROICoords{S}(i,3)-1)]);
            
            NewFile = File;
            TempFile = File;
            TempFile.img(RightROILInd{S}) = rhomat(1:length(RightROIInd{S}),i);
            NewFile.img = NewFile.img + TempFile.img;
            niigzsave(NewFile,[dir '/ForFreeSurfer/Results/R_' results '_Results/' subcortical '/CorrVoxels/' num2str(RightROICoords{S}(i,1)-1) '_' num2str(RightROICoords{S}(i,2)-1) '_' num2str(RightROICoords{S}(i,3)-1)]);
       end
    end

    matlabpool close
end
        
        