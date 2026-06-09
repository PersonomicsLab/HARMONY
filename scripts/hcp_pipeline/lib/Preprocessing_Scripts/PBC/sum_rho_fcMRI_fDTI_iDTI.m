function [rhomat] = sum_rho_fcMRI_fDTI_iDTI(dir)
%Create weighted four fiber matrix
    
    hemispheres = ['L';'R'];
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        fcMRIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_Results'];
        fDTIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new'];
        iDTIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new'];
        
        fDTI_matrix2 = load([fDTIresultdir '/sfdt_matrix2f_3mmROIs_rho.mat']);      
        iDTI_matrix2 = load([iDTIresultdir '/sfdt_matrix2i_3mmROIs_rho.mat']);
        fcMRI_matrix2 = load([fcMRIresultdir '/fcMRI_matrix2_rho.mat']);
        
        for x=1:length(fcMRI_matrix2.ROI_matrix)
            for y=1:length(fcMRI_matrix2.ROI_matrix)
              if fcMRI_matrix2.ROI_matrix(x,y)==1
                  fcMRI_matrix2.ROI_matrix(x,y) = fcMRI_matrix2.ROI_matrix(x,y) - 0.000000000000001; %1x10^-15
              end
            end
        end
        
        for x=1:length(fDTI_matrix2.ROI_matrix)
            for y=1:length(fDTI_matrix2.ROI_matrix)
              if fDTI_matrix2.ROI_matrix(x,y)==1
                  fDTI_matrix2.ROI_matrix(x,y) = fDTI_matrix2.ROI_matrix(x,y) - 0.000000000000001; %1x10^-15
              end
            end
        end
        
        for x=1:length(iDTI_matrix2.ROI_matrix)
            for y=1:length(iDTI_matrix2.ROI_matrix)
              if iDTI_matrix2.ROI_matrix(x,y)==1
                  iDTI_matrix2.ROI_matrix(x,y) = iDTI_matrix2.ROI_matrix(x,y) - 0.000000000000001; %1x10^-15
              end
            end
        end

        
        ROI_matrix = (FisherTransform(fcMRI_matrix2.ROI_matrix) + FisherTransform(fDTI_matrix2.ROI_matrix) + FisherTransform(iDTI_matrix2.ROI_matrix)) / 3;
        clear fcMRI_matrix2 fDTI_matrix2 iDTI_matrix2
        matrix2name = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined/fcMRI_fDTI_iDTI_avg_matrix2_z'];
        save(matrix2name, 'ROI_matrix', '-v7.3');
        
    end

end