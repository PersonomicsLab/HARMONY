function [ output_args ] = normalizematrix3(dir,hemispheresSTRING,results,meshname,normiterations,SmoothingFWHM,makeautoloader)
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

        fdt_node_mat = gifti([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix3_s' SmoothingFWHM '.gii']);
        fdt_node_mat = fdt_node_mat.cdata;
        giftimetricsave(gifti(mean(fdt_node_mat,1)),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/OriginalMean_matrix3_acrosscolumns_' meshname 'k_fs_LR'],['OriginalMean_matrix3_acrosscolumns']);
        giftimetricsave(gifti(mean(fdt_node_mat,2)'),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/OriginalMean_matrix3_acrossrows_' meshname 'k_fs_LR'],['OriginalMean_matrix3_acrossrows']);
        fdt_node_mat_mean = mean(mean(fdt_node_mat));
        myones = single(ones(size(fdt_node_mat, 1), 1));
        for i = 1:normiterations
            %i
            meanrows = single(sqrt(mean(fdt_node_mat, 2)));
            meancols = meanrows';
            fdt_node_mat = fdt_node_mat ./ meanrows(:, myones);
            fdt_node_mat = fdt_node_mat ./ meancols(myones, :);%don't need to transpose myones, indexing arrays are always used flat
        end

        fdt_node_mat = fdt_node_mat * fdt_node_mat_mean;
        fdt_node_mat = round(fdt_node_mat);

        giftimetricsave(gifti(mean(fdt_node_mat,1)),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/NormMean_matrix3_acrosscolumns_' meshname 'k_fs_LR'],['NormMean_matrix3_acrosscolumns']);
        giftimetricsave(gifti(mean(fdt_node_mat,2)'),[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/NormMean_matrix3_acrossrows_' meshname 'k_fs_LR'],['NormMean_matrix3_acrossrows_']);
        %fdt_node_mat = fdt_node_mat'; %Calculate te Gradients Across the other dimension

        if strcmp(makeautoloader, 'true')
            MakeAutoloader(fdt_node_mat,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/norm_Metrics'],[meshname 'k_fs_LR']);
        end

        fdt_node_matname = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix3_s' SmoothingFWHM '_norm'];
        %save(fdt_node_matname,'fdt_node_mat','-v7.3');
        save(gifti(fdt_node_mat),[fdt_node_matname '.gii'],'ExternalFileBinary');
        clear fdt_node_mat 
    end
end

