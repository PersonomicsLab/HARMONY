function [ Intercept ] = fcMRI_DTI_autoweight_and_combine(dir,hemispheresSTRING,subject,resultsfcMRI,resultsDTI,resultscombined,fcMRIGradName)
%UNTITLED3 Summary of this function goes here
%   Detailed explanation goes here
    matlabpool open 2
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    InitialGuessMean = 3;
    InitialRangeOfGuess = 0.5;
    FinalRangeOfGuess = 0.1;
    
    LR_masks = load([dir '/../FromAlex/LR_pitt_masks']);
    
    for h = 1:length(hemispheres(:,1))
        fcMRI = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultsfcMRI '/fcMRI_matrix2_3mmROIs_rho.mat' ]);
        DTI = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultsDTI '/sfdt_matrix2fi_avg_indirect_3mmROIs_rho.mat' ]);
        fcMRIMap = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultsfcMRI '/' fcMRIGradName '_Borders.mat'],'dtiEdges');
        DTIMap = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultsDTI '/fDTI_iDTI_avg_indirect_Borders.mat'],'dtiEdges');
        switch hemispheres(h,:)
            case 'L'
                fcMRIMap.dtiEdges(find(~logical(LR_masks.left_mask)))=0;
                DTIMap.dtiEdges(find(~logical(LR_masks.left_mask)))=0;
            case 'R'
                fcMRIMap.dtiEdges(find(~logical(LR_masks.right_mask)))=0;
                DTIMap.dtiEdges(find(~logical(LR_masks.right_mask)))=0;          
        end

        Guesses = [(InitialGuessMean - InitialRangeOfGuess) (InitialGuessMean + InitialRangeOfGuess)];
        Intercept = AutoWeightGuesser(dir,hemispheres(h,:),resultscombined,Guesses,fcMRI,DTI,fcMRIMap,DTIMap,LR_masks);
        Guesses = [(Intercept - FinalRangeOfGuess) (Intercept + FinalRangeOfGuess)];
        Intercept = AutoWeightGuesser(dir,hemispheres(h,:),resultscombined,Guesses,fcMRI,DTI,fcMRIMap,DTIMap,LR_masks);
        
        ROI_matrix = fcMRI.ROI_matrix + ( Intercept * DTI.ROI_matrix );
        ROI_matrixname = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultscombined '/fcMRI_fDTI_iDTI_avg_wt' num2str(Intercept) '_matrix2_3mmROIs_rho.mat'];
        save(ROI_matrixname,'ROI_matrix','-v7.3');
        AlexPath = [ dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultscombined ];
        AlexPrefix = [ '/fcMRI_fDTI_iDTI_avg_wt' num2str(Intercept) ];
        fc_areas_v8_0_batch('d',AlexPath,hemispheres(h,:),AlexPrefix,'matrix2','rho','mm_int_border.mat');
        Final = load([AlexPath '/fcMRI_fDTI_iDTI_avg_wt' num2str(Intercept) '_matrix2_3mmROIs_rho_gradientFilter_normal_sigma0.85_magThres0_sdThres0_edge_grids.mat'],'dtiEdges');
        switch hemispheres(h,:)
            case 'L'
                Final.dtiEdges(find(~logical(LR_masks.left_mask)))=0;
            case 'R'
                Final.dtiEdges(find(~logical(LR_masks.right_mask)))=0;
        end
        [I,J,Final] = find(Final.dtiEdges);
        [I,J,fcMRIv] = find(fcMRIMap.dtiEdges);
        [I,J,DTIv] = find(DTIMap.dtiEdges);

        clear I J

        CorrVars(:,1:3) = [Final fcMRIv DTIv];

        CorrScores = corrcoef(CorrVars);

        FinalDTI = CorrScores(1,3);
        FinalfcMRI = CorrScores(1,2);

        if abs(FinalDTI - FinalfcMRI) > 0.01
            abs(FinalDTI - FinalfcMRI)
            disp('Autoweight Failed To Converge')
        else
            unix(['MakeGradients.sh ' dir ' ' hemispheres(h,:) ' ' resultscombined ' Human ' subject ' white ' AlexPrefix ' matrix2 rho fcMRI_fDTI_iDTI_avg_wt' num2str(Intercept) ]);
            unix(['echo ' num2str(Intercept) ' > ' AlexPath '/Intercept.txt']);
        end
        clear CorrVars
    end
end

function [ Intercept ] = AutoWeightGuesser(dir,hemisphere,resultscombined,Guesses,fcMRI,DTI,fcMRIMap,DTIMap,LR_masks)
    ROI_matrix = fcMRI.ROI_matrix + ( Guesses(1) * DTI.ROI_matrix );
    ROI_matrixname = [dir '/ForFreeSurfer/Results/' hemisphere resultscombined '/fcMRI_fDTI_iDTI_avg_wt' num2str(Guesses(1)) '_matrix2_3mmROIs_rho.mat'];
    save(ROI_matrixname,'ROI_matrix','-v7.3');
    ROI_matrix = fcMRI.ROI_matrix + ( Guesses(2) * DTI.ROI_matrix );
    ROI_matrixname = [dir '/ForFreeSurfer/Results/' hemisphere resultscombined '/fcMRI_fDTI_iDTI_avg_wt' num2str(Guesses(2)) '_matrix2_3mmROIs_rho.mat'];
    save(ROI_matrixname,'ROI_matrix','-v7.3');
    clear ROI_matrix
    AlexPath = [ dir '/ForFreeSurfer/Results/' hemisphere resultscombined ];

    parfor g=1:2
      AlexPrefix = [ '/fcMRI_fDTI_iDTI_avg_wt' num2str(Guesses(g)) ];
      fc_areas_v8_0_batch('d',AlexPath,hemisphere,AlexPrefix,'matrix2','rho','mm_int_border.mat');
    end

    LowGuessMap = load([AlexPath '/fcMRI_fDTI_iDTI_avg_wt' num2str(Guesses(1)) '_matrix2_3mmROIs_rho_gradientFilter_normal_sigma0.85_magThres0_sdThres0_edge_grids.mat'],'dtiEdges');
    HighGuessMap = load([AlexPath '/fcMRI_fDTI_iDTI_avg_wt' num2str(Guesses(2)) '_matrix2_3mmROIs_rho_gradientFilter_normal_sigma0.85_magThres0_sdThres0_edge_grids.mat'],'dtiEdges');

    switch hemisphere
        case 'L'
            LowGuessMap.dtiEdges(find(~logical(LR_masks.left_mask)))=0;
            HighGuessMap.dtiEdges(find(~logical(LR_masks.left_mask)))=0;
        case 'R'
            LowGuessMap.dtiEdges(find(~logical(LR_masks.right_mask)))=0;
            HighGuessMap.dtiEdges(find(~logical(LR_masks.right_mask)))=0;
    end

    [I,J,LowGuess] = find(LowGuessMap.dtiEdges);
    [I,J,HighGuess] = find(HighGuessMap.dtiEdges);
    [I,J,fcMRI] = find(fcMRIMap.dtiEdges);
    [I,J,DTI] = find(DTIMap.dtiEdges);

    clear I J

    CorrVars(:,1:4) = [LowGuess HighGuess fcMRI DTI];

    CorrScores = corrcoef(CorrVars);

    HighGuessDTI = CorrScores(2,4);
    HighGuessfcMRI = CorrScores(2,3);

    LowGuessDTI = CorrScores(1,4);
    LowGuessfcMRI = CorrScores(1,3);

    Intercept = (( Guesses(2) - Guesses(1) ) / ((HighGuessfcMRI - HighGuessDTI) - (LowGuessfcMRI - LowGuessDTI)) * (0 - (LowGuessfcMRI - LowGuessDTI))) + Guesses(1);
end