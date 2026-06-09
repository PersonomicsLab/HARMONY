function corr2border_converter_new_batch(dir,hemispheresSTRING,results)
%Batch for converting gradient maps to border files

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
matlabpool open 
    for h = 1:length(hemispheres(:,1))
        corrdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        atlas = load([dir '/FromAlex/' hemispheres(h,:) '_full_3mm_intM_border.mat']);
        IJK = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/Midthickness_IJKfromXYZ_3mm']);
        corrs = load([corrdir '/fcMRI_matrix2_3mmROIs_rho_grid_matrix.mat']); 
        numvox = length(corrs.dti_grid_matrix);
        
        parfor i = 1:numvox 
            i
            
            basename = [corrdir '/Corrs/Voxel' num2str(i) '__' num2str(IJK.IJK(i,1)) '_' num2str(IJK.IJK(i,2)) '_' num2str(IJK.IJK(i,3))];
            
            input_matrix=corrs.dti_grid_matrix(:,:,i);
            node_atlas = atlas.node_atlas;
            m = length(node_atlas(:,1));
            
            %Begin Alex's Code
            
            %im_max=max(max(input_matrix));
            im_min=min(min(input_matrix));
            im_thres=im_min-1;
            level='full';
            
            fido=fopen([basename '.border'],'w');

            fprintf(fido,'BeginHeader\n');
            fprintf(fido,'caret-version 5.5\n');
            fprintf(fido,'configuration_id FIDUCIAL\n');
            fprintf(fido,'encoding ASCII\n');
            fprintf(fido,'EndHeader\n');
            fprintf(fido,'%g\n',m);

            for k=1:m
                l=node_atlas(k,2)+1;
                j=node_atlas(k,1)+1;
                if (input_matrix(l,j)>im_thres) 
                    fprintf(fido,'%g 1 %s_%s_%03.3u_Grid_%g_%g 25.000000 %6.4g 0.000000 0.000000\n',k-1,hemispheres(h,:),level,input_matrix(l,j),j-1,l-1,input_matrix(l,j));
                    fprintf(fido,'0.000000 0.000000 0.000000\n');
                    fprintf(fido,'0 0 %g %g %g 0.000000\n',node_atlas(k,3),node_atlas(k,4),node_atlas(k,5));
                end
            end
            fclose(fido);
            %End Alex's Code
        end
    end
end
    