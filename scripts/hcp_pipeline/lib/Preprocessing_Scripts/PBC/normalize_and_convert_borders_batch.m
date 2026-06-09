function [norm_eta_dti] = normalize_and_convert_borders_batch(subdir,results,hemispheresSTRING,gradient,surface)
%Normalize dti and eta gradients and add them together

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    switch surface
        case 'white'
            atlasname = '_full_3mm_int_border.mat';
        case 'midthickness'
            atlasname = '_full_3mm_intM_border.mat';
    end
    
    LR_masks = load([subdir '/../FromAlex/LR_pitt_masks']);

    for h = 1:length(hemispheres(:,1))

        resultdir = [subdir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

        %Read in gradient maps
        dtigradient = load([resultdir '/' gradient '_Borders.mat']);

        dtigrad = dtigradient.dtiEdges;

        %Normalize gradient maps
        if h == 1
            dtigrad(find(~logical(LR_masks.left_mask)))=0;
            meandti = mean(dtigrad(logical(LR_masks.left_mask)));
            stddti = std(dtigrad(logical(LR_masks.left_mask)));
        elseif h == 2
            dtigrad(find(~logical(LR_masks.right_mask)))=0;
            meandti = mean(dtigrad(logical(LR_masks.right_mask)));
            stddti = std(dtigrad(logical(LR_masks.right_mask)));
        end

        normdtigrad = (dtigrad-meandti)/stddti;

        %Output normalized gradient maps
        dtigradname = [resultdir '/norm' gradient '_Borders'];
        save(dtigradname, 'normdtigrad','-v7.3');

        atlas = load([subdir '/FromAlex/' hemispheres(h,:) atlasname]);
        
            
        basename = dtigradname;
            
        input_matrix=normdtigrad;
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