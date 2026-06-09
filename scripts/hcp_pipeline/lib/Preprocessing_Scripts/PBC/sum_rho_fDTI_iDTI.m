function [rhomat] = sum_rho_fDTI_iDTI(dir)
    
    hemispheres = ['L';'R'];
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        DTIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new_indirect'];
        
        fDTI_matrix2 = load([DTIresultdir '/sfdt_matrix2f_3mmROIs_rho.mat']);      
        iDTI_matrix2 = load([DTIresultdir '/sfdt_matrix2i_3mmROIs_rho.mat']);
        
        ROI_matrix = (fDTI_matrix2.ROI_matrix + iDTI_matrix2.ROI_matrix) / 2;
        clear fDTI_matrix2 iDTI_matrix2
        matrix2name = [DTIresultdir '/fDTI_iDTI_avg_matrix2_rho'];
        save(matrix2name, 'ROI_matrix', '-v7.3');
        
    end

end
