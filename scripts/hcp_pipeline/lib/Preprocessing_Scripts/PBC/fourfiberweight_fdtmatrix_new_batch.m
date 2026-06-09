function [fdt_matrix_weighted] = fourfiberweight_fdtmatrix_new_batch(dir,hemispheresSTRING,results,numfibers)
%Create weighted four fiber matrix
    
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    for h = 1:length(hemispheres(:,1))
        
        h
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
        X = coords.img(:,1)+1;
        Y = coords.img(:,2)+1;
        Z = coords.img(:,3)+1;
        
        %Read in first fiber and fiber weight
        fdt_mat = niigzopen([resultdir '/1/fdt_matrix2']);
        fibweight = niigzopen([dir '/ForFreeSurfer/mean_f1samples_str3_sinc']);
        fibweighttot = double(fibweight.img);

        %Prepare fdt header
        fdt_matrix_weighted = fdt_mat;
        matrix_weight_name = [resultdir '/fdt_matrix2_direct'];

        %Initiate merged fiber matrix 
        fdt_matrix_weighted.img = zeros(size(fdt_matrix_weighted.img));
            
        %Weight first fiber
        for n=1:length(coords.img)
            fdt_mat.img(n,:) = fdt_mat.img(n,:)*double(fibweight.img(X(n),Y(n),Z(n)));
        end
            
        %Add first fiber to fiber matrix
        fdt_matrix_weighted.img = fdt_matrix_weighted.img + double(fdt_mat.img);

        clear fibweight fdt_mat

        %Add remaining fibers to matrix
        for i=2:numfibers
                
            i
            %Read in fiber and fiber weight
            fdt_mat = niigzopen([resultdir '/' num2str(numfibers) '/fdt_matrix2']);
            fibweight = niigzopen([dir '/ForFreeSurfer/mean_f' num2str(i) 'samples_str3_sinc']);
            fibweighttot = fibweighttot + double(fibweight.img);
            
            %Weight fiber
            for t=1:length(coords.img)
                fdt_mat.img(t,:) = fdt_mat.img(t,:)*double(fibweight.img(X(t),Y(t),Z(t)));
            end
                
            %Add fiber to fiber matrix
            fdt_matrix_weighted.img = fdt_matrix_weighted.img + double(fdt_mat.img);
              
            clear fibweight fdt_mat

        end
            
        %Normalize values
        for t=1:length(coords.img)
            fdt_matrix_weighted.img(t,:) = fdt_matrix_weighted.img(t,:)*(1/double(fibweighttot(X(t),Y(t),Z(t))));
        end
            
        %Save fiber matrix as nifti
        niigzsave(fdt_matrix_weighted, matrix_weight_name);
            
        clear fdt_matrix_weighted 
    end
end
