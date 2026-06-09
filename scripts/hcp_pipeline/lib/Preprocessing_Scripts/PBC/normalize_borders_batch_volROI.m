function [norm_eta_dti] = normalize_borders_batch_volROI(subdir)
%Normalize dti and eta gradients and add them together

hemispheres = ['L';'R'];
%dir = '/media/1TB/Pittsburgh_Competition/';
%subdir = '/media/1TB/Pittsburgh_Competition/Subject1';
%subject = '0';
LR_masks = load([subdir '/../ForAlex/LR_pitt_masks']);

    for h = 1:length(hemispheres(:,1))
%for h=2
        resultdir = [subdir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_pd/'];

        %Read in gradient maps
        dtigradient = load([resultdir 'sfdt_matrix2_3mmROIs_rho_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat']);

        dtigrad = dtigradient.dtiEdges;

        %Normalize gradient maps
        if h == 1
            dtigrad(find(~logical(LR_masks.left_mask)))=0;
            meandti = mean(dtigrad(logical(LR_masks.left_mask)));
            stddti = std(dtigrad(logical(LR_masks.left_mask)));
        elseif h == 2
            dtigrad(find(~logical(LR_masks.right_mask)))=0;
            meandti = mean(dtigrad(logical(LR_masks.right_mask)));
            stddti = std(dtigrad(logical(LR_masks.right_mask)));
        end

        normdtigrad = (dtigrad-meandti)/stddti;

        %Output normalized gradient maps

        dtigradname = [resultdir 'normsfdt_matrix2_3mmROIs_rho_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
        %dtigradname = [resultdir '/normsubject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_dti_m2_smoothed_corr_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
        %etagradname = [resultdir '/normsubject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_eta_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
        save(dtigradname, 'normdtigrad','-v7.3');
        %save(etagradname,'normetagrad','-v7.3');

        %Add gradient maps
        %norm_eta_dti = normdtigrad + normetagrad;

        %etadtigradname = [resultdir '/normsubject_p0' subject '_' hemispheres(h,:) '_dti+eta_gradientmap'];
        %save(etadtigradname,'norm_eta_dti','-v7.3');

    end
end