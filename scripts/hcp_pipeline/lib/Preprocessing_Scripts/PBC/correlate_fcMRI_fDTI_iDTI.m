function [rhomat] = correlate_fcMRI_fDTI_iDTI(dir)
%Create weighted four fiber matrix
    
    hemispheres = ['L';'R'];
    %hemispheres = ['L'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined'];
        
             
        %Read in matrix to be correlated
        %fdt_mat = niigzopen([resultdir '/newfdt_matrix' num2str(m)]);
        fdt_mat = load([resultdir '/fcMRI_fDTI_iDTI_Combined_matrix2']);
        %rhomat = fdt_mat;
        mat = double(fdt_mat.matrix2)';
        fdt_mat.matrix2 = 0;
        %mat = fdt_mat.squareROI_matrix';
        rhomatname =[resultdir '/fcMRI_fDTI_iDTI_Combined_matrix2_rho'];
        %pvalmatname =[resultdir '/fdt_matrix' num2str(m) '_pval'];
        [ROI_matrix] = corrcoef(mat);
            
        %Save correlation matrix 
        %niigzsave(rhomat, rhomatname);
        save(rhomatname,'ROI_matrix');
        %niigzsave(pvalmat,pvalmatname);
        clear fdt_mat mat rhomat rhomatname
    end
end
