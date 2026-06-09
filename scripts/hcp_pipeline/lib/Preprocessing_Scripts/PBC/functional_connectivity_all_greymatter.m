function [zmat] = functional_connectivity_all_greymatter(dir,hemispheresSTRING,subject,InputName,results,subcorticalSTRING,FWHM,MeshSize,ReRunFc)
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
    runit = 'false';
    if strcmp(ReRunFc,'n') && exist([dir '/ForFreeSurfer/Results/' results '.mat'],'file') == 0
      runit = 'true';
    end
    if strcmp(ReRunFc,'y')
      runit = 'true';
    end
    if strcmp(runit, 'true')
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
    end
    if strcmp(runit, 'false')
      clear allgreymattertcs
      load([dir '/ForFreeSurfer/Results/' results])
    end
    
    %Save Functional Connectivity Data Left Surface and Correlate
    %Connectivity Patterns
    fcs = zmat(:,1:length(nodes));
    rhomat = corrcoef(fcs);
    fcsLS = fcs(1:length(nodes),1:length(nodes));
    fcsRS = fcs(length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes),1:length(nodes));
    fcsLSub = fcs(length(nodes) + 1:length(nodes) + leftsubcorticallength,1:length(nodes));
    fcsRSub = fcs(length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength,1:length(nodes));
    clear fcs
    File.img = single(zeros(size(File.img)));
    parfor i=1:length(nodes)
        giftimetricsave(gifti(fcsLS(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/L_Metrics/' zeropadstring(i-1,5) '_' MeshSize 'k_fs_LR'],['L_' num2str(i-1)]);
        giftimetricsave(gifti(fcsRS(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/R_Metrics/' zeropadstring(i-1,5) '_' MeshSize 'k_fs_LR'],['R_' num2str(i-1)]); 
        giftimetricsave(gifti(rhomat(:,i)),[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/CorrMetrics/' zeropadstring(i-1,5) '_' MeshSize 'k_fs_LR'],['L_' num2str(i-1)]);        
    end
    clear fcsLS fcsRS rhomat
    parfor i=1:length(nodes)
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
        niigzsave(NewFile,[dir '/ForFreeSurfer/Results/L_' results '_Results/Cortex/Voxels/' zeropadstring(i-1,5)]);
    end
        
    %Save Functional Connectivity Data Right Surface and Correlate
    %Connectivity Patterns
    fcs = zmat(:,length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes));
    rhomat = corrcoef(fcs);
    fcsLS = fcs(1:length(nodes),1:length(nodes));
    fcsRS = fcs(length(nodes) + leftsubcorticallength + 1:length(nodes) + leftsubcorticallength + length(nodes),1:length(nodes));
    fcsLSub = fcs(length(nodes) + 1:length(nodes) + leftsubcorticallength,1:length(nodes));
    fcsRSub = fcs(length(nodes) + leftsubcorticallength + length(nodes) + 1:length(nodes) + leftsubcorticallength + length(nodes) + rightsubcorticallength,1:length(nodes));
    clear fcs
    File.img = single(zeros(size(File.img)));
    parfor i=1:length(nodes)
        giftimetricsave(gifti(fcsLS(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/L_Metrics/' zeropadstring(i-1,5) '_' MeshSize 'k_fs_LR'],['L_' num2str(i-1)]);
        giftimetricsave(gifti(fcsRS(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/R_Metrics/' zeropadstring(i-1,5) '_' MeshSize 'k_fs_LR'],['R_' num2str(i-1)]); 
        giftimetricsave(gifti(rhomat(:,i)),[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/CorrMetrics/' zeropadstring(i-1,5) '_' MeshSize 'k_fs_LR'],['R_' num2str(i-1)]);
    end
    clear fcsLS fcsRS rhomat
    parfor i=1:length(nodes)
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
        niigzsave(NewFile,[dir '/ForFreeSurfer/Results/R_' results '_Results/Cortex/Voxels/' zeropadstring(i-1,5)]);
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
        
        