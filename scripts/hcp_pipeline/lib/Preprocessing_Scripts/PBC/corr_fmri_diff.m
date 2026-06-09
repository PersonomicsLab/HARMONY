function [matimage] = corr_fmri_diff(varargin)
%Find correlation between functional connectivity and structural
%connectivity for each seed
    
    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    %for h = 1:length(hemispheres(:,1))
    for h = 1
        
        diffmatrix = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new_indirect/fDTI_iDTI_avg_matrix2_3mmROIs_rho']);
        fmrimatrix = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_Results/fcMRI_matrix2_3mmROIs_rho']);      
        load([dir '/FromAlex/' hemispheres(h,:) '_full_3mm_int_border.mat'], 'node_atlas');
        
        
        corrfmdi = zeros(1,length(diffmatrix.ROI_matrix(:,1)));
        for i = 1:length(diffmatrix.ROI_matrix(:,1))
            i
            [r p] = corrcoef(diffmatrix.ROI_matrix(i,:)',fmrimatrix.ROI_matrix(i,:)');
            corrfmdi(i) = r(1,2);
            
        end
        
        matimage = zeros(max(node_atlas(:,2))+1,max(node_atlas(:,1))+1);
        for j = 1:length(node_atlas(:,1))
            
            matimage(node_atlas(j,2),node_atlas(j,1)) = corrfmdi(j);
        
        end
            
        matimagename = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new_indirect/corr_fmri_diff'];
        save(matimagename, 'matimage');
        
    end

end
