function [rhomat] = sum_rho_fDTI_iDTI_batch(dir,hemispheresSTRING,results)
    
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    matricies = ['f';'i'];


    directindirect = {'direct' 'indirect'};

    for h = 1:length(hemispheres(:,1))
        h
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

        for di = 1:length(directindirect(1,:))
            di
        
            %Read in subject directory and fdt coordinates
            fDTI_matrix2 = load([resultdir '/sfdt_matrix2f_' char(directindirect(1,di)) '_3mmROIs_rho.mat']);      
            iDTI_matrix2 = load([resultdir '/sfdt_matrix2i_' char(directindirect(1,di)) '_3mmROIs_rho.mat']);

            ROI_matrix = (fDTI_matrix2.ROI_matrix + iDTI_matrix2.ROI_matrix) / 2;
            clear fDTI_matrix2 iDTI_matrix2
            matrix2name = [resultdir '/sfdt_matrix2fi_avg_' char(directindirect(1,di)) '_3mmROIs_rho.mat'];
            save(matrix2name, 'ROI_matrix', '-v7.3');            
        end
    end
end
