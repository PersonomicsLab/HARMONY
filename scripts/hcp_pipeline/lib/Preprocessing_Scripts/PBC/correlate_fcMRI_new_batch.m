function [rhomat] = correlate_fcMRI_new_batch(dir,hemispheresSTRING,results)

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        
             
        %Read in matrix to be correlated
        fdt_mat = load([resultdir '/fcMRI_matrix2.mat']);
        mat = double(fdt_mat.fcMRIs_mat)';
        clear fdt_mat
        rhomatname =[resultdir '/fcMRI_matrix2_3mmROIs_rho'];
        [ROI_matrix] = corrcoef(mat);
            
        %Save correlation matrix 
        save(rhomatname,'ROI_matrix');
        clear mat rhomat rhomatname
    end
end
