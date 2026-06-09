function [norm_eta_dti] = norm_add_dti_eta(varargin)
%Normalize dti and eta gradients and add them together

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/';
subdir = '/media/1TB/Pittsburgh_Competition/Subject1';
subject = '0';
LR_masks = load([dir '/ForAlex/LR_pitt_masks']);

for h = 1:length(hemispheres(:,1))

    resultdir = [subdir '/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/'];

    %Read in gradient maps
    dtigradient = load([resultdir '/gausssmoothnewaddnormROI_fdt_matrix2_3mmROIs_rho_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat']);
    %dtigradient = load([resultdir '/subject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_dti_m2_smoothed_corr_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat']);
    %etagradient = load([resultdir '/subject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_eta_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat']);
    
    dtigrad = dtigradient.dtiEdges;
    %etagrad = etagradient.etaEdges;
    
    %Normalize gradient maps
    if h == 1
        dtigrad(find(~logical(LR_masks.left_mask)))=0;
       % etagrad(find(~logical(LR_masks.left_mask)))=0;
        meandti = mean(dtigrad(logical(LR_masks.left_mask)));
       % meaneta = mean(etagrad(logical(LR_masks.left_mask)));
        stddti = std(dtigrad(logical(LR_masks.left_mask)));
       % stdeta = std(etagrad(logical(LR_masks.left_mask)));
    else
        dtigrad(find(~logical(LR_masks.right_mask)))=0;
       % etagrad(find(~logical(LR_masks.right_mask)))=0;
        meandti = mean(dtigrad(logical(LR_masks.right_mask)));
       % meaneta = mean(etagrad(logical(LR_masks.right_mask)));
        stddti = std(dtigrad(logical(LR_masks.right_mask)));
       % stdeta = std(etagrad(logical(LR_masks.right_mask)));
    end

    normdtigrad = (dtigrad-meandti)/stddti;
    %normetagrad = (etagrad-meaneta)/stdeta;
    
    %Output normalized gradient maps
    
    dtigradname = [resultdir 'normgausssmoothnewaddnormROI_fdt_matrix2_3mmROIs_rho_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids'];
    %dtigradname = [resultdir '/normsubject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_dti_m2_smoothed_corr_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
    %etagradname = [resultdir '/normsubject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_eta_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
    save(dtigradname,'normdtigrad','-v7.3');
    %save(etagradname,'normetagrad','-v7.3');
    
    %Add gradient maps
    %norm_eta_dti = normdtigrad + normetagrad;
    
    %etadtigradname = [resultdir '/normsubject_p0' subject '_' hemispheres(h,:) '_dti+eta_gradientmap'];
    %save(etadtigradname,'norm_eta_dti','-v7.3');
    
end
end