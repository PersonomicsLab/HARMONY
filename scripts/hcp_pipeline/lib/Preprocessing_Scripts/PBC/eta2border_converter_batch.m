function eta2border_converter_batch(subdir,subject)
%Batch for converting gradient maps to border files

hemispheres = ['L';'R'];
%subdir = '/media/1TB/Pittsburgh_Competition/Subject1';

    for h = 1:length(hemispheres(:,1))
    %for h = 1
        etadir = [subdir '/ForFreeSurfer/Results/fcMRI_Results'];
        atlas = load([subdir '/FromAlex/' hemispheres(h,:) '_full_3mm_intM_border.mat']);
        IJK = load([subdir '/FromAlex/' hemispheres(h,:) '_M_IJKfromXYZ_3mm.mat']);
        etas = load([etadir '/FromAlex/' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_eta_grid_matrix.mat']); 
        numvox = length(etas.eta_grid_matrix);
        
        for i = 1:numvox 
            i
            
            basename = [etadir '/Etas/' hemispheres(h,:) '/Voxel' num2str(i) '__' num2str(IJK.IJK(i,1)) '_' num2str(IJK.IJK(i,2)) '_' num2str(IJK.IJK(i,3))];
            
            input_matrix=etas.eta_grid_matrix(:,:,i);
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
    