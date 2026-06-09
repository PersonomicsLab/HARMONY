function [ output_args ] = finalizematrix3(dir,hemispheresSTRING,results,meshname,SmoothingFWHM,makeautoloader)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    for h = 1:length(hemispheres(:,1))
        hemisphere = hemispheres(h,:);


        if strcmp(makeautoloader, 'true')
            fdt_corr_mat = gifti([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix3_s' SmoothingFWHM '_norm_corr.gii']);
            fdt_corr_mat = fdt_corr_mat.cdata;
            giftimetricsave(gifti(mean(fdt_corr_mat,1)),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/CorrMean_matrix3_acrosscolumns_' meshname 'k_fs_LR'],[hemisphere '_CorrMean_matrix3_acrosscolumns']);
            giftimetricsave(gifti(mean(fdt_corr_mat,2)'),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/CorrMean_matrix3_acrossrows_' meshname 'k_fs_LR'],[hemisphere '_CorrMean_matrix3_acrossrows']);
            MakeAutoloader(fdt_corr_mat,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/CorrMetrics'],[meshname 'k_fs_LR']);
            clear fdt_corr_mat
        end
        
        fdt_grads_mat = gifti([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix3_s' SmoothingFWHM '_norm_corr_grad.gii']);
        fdt_grads_mat = fdt_grads_mat.cdata;
        giftimetricsave(gifti(mean(fdt_grads_mat,1)),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/GradMean_matrix3_acrosscolumns_' meshname 'k_fs_LR'],[hemisphere '_GradMean_matrix3_acrosscolumns']);
        giftimetricsave(gifti(mean(fdt_grads_mat,2)'),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/GradMean_matrix3_acrossrows_' meshname 'k_fs_LR'],[hemisphere '_GradMean_matrix3_acrossrows']);
        giftimetricsave(gifti(std(fdt_grads_mat)),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/GradStd_matrix3_acrosscolumns_' meshname 'k_fs_LR'],[hemisphere '_GradStd_matrix3_acrosscolumns']);
        giftimetricsave(gifti(std(fdt_grads_mat')),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/GradStd_matrix3_acrossrows_' meshname 'k_fs_LR'],[hemisphere '_GradStd_matrix3_acrossrows']);

        if strcmp(makeautoloader, 'true')
            MakeAutoloader(fdt_grads_mat,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/grad_Metrics'],[meshname 'k_fs_LR']);
        end

        clear fdt_grads_mat   
    end
end

