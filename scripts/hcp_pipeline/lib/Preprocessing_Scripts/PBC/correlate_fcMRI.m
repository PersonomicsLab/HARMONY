function [rhomat] = correlate_fcMRI(dir)

    
    hemispheres = ['L';'R'];
    %hemispheres = ['L'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/fcMRI_Results'];
        
             
        %Read in matrix to be correlated
        %fdt_mat = niigzopen([resultdir '/newfdt_matrix' num2str(m)]);
        fdt_mat = load([resultdir '/' hemispheres(h,:) '_fcMRI_matrix2.mat']);
        %rhomat = fdt_mat;
        mat = double(fdt_mat.fcMRI)';
        fdt_mat.fcMRI = 0;
        %mat = fdt_mat.squareROI_matrix';
        rhomatname =[resultdir '/' hemispheres(h,:) '_fcMRI_matrix2_rho'];
        %pvalmatname =[resultdir '/fdt_matrix' num2str(m) '_pval'];
        [ROI_matrix] = corrcoef(mat);
            
        %Save correlation matrix 
        %niigzsave(rhomat, rhomatname);
        save(rhomatname,'ROI_matrix');
        %niigzsave(pvalmat,pvalmatname);
        clear fdt_mat mat rhomat rhomatname
    end
end
