function [fdt_matrix_weighted] = fourfiberweight_fdtmatrix_batch(dir,numfibers)
%Create weighted four fiber matrix
    
    %Determine the number of fibers to be processed
    %if nargin<1
    %    numfibers = 4;
    %else
    %    numfibers = varargin{1};
    %end
    
    hemispheres = ['L';'R'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    
    
    for h = 1:length(hemispheres(:,1))
        
        h
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd'];
        coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
        X = coords.img(:,1)+1;
        Y = coords.img(:,2)+1;
        Z = coords.img(:,3)+1;
        
        for m = 2
        
            m
            %Read in first fiber and fiber weight
            fdt_mat = niigzopen([resultdir '/1/fdt_matrix' num2str(m)]);
            mat = fdt_mat.img;
            fibweight = niigzopen([dir '/ForFreeSurfer/mean_f1samples_str3_sinc']);
            fibweighttot = double(fibweight.img);

            %Prepare fdt header
            fdt_matrix_weighted = fdt_mat;
            matrix_weight_name = [resultdir '/fdt_matrix' num2str(m)];

            %Initiate merged fiber matrix 
            fdt_matrix_weighted.img = zeros(size(fdt_matrix_weighted.img));
            %trans = zeros((size(fdt_matrix_weighted.img)));
            
            %Build weight transform matrix
            %for n=1:length(coords.img)
            %    trans(n,n) = double(fibweight.img(X(n),Y(n),Z(n)));
            %end
            
            for n=1:length(coords.img)
                mat(n,:) = mat(n,:)*double(fibweight.img(X(n),Y(n),Z(n)));
            end
            
            %Weight first fiber
            %mat = double(trans)*double(mat);
            
            %Add first fiber to fiber matrix
            fdt_matrix_weighted.img = fdt_matrix_weighted.img + double(mat);

            clear fibweight mat fdt_mat

            %Add remaining fibers to matrix
            for i=2:numfibers
                
                i
                %Read in fiber and fiber weight
                fdt_mat = niigzopen([resultdir '/' num2str(numfibers) '/fdt_matrix' num2str(m)]);
                mat = fdt_mat.img;
                fibweight = niigzopen([dir '/ForFreeSurfer/mean_f' num2str(i) 'samples_str3_sinc']);
                fibweighttot = fibweighttot + double(fibweight.img);
                
                for t=1:length(coords.img)
                    mat(t,:) = mat(t,:)*double(fibweight.img(X(t),Y(t),Z(t)));
                end
                
                
                %Build weight transform matrix
                %for j=1:length(coords.img)
                %   trans(j,j) = double(fibweight.img(X(j),Y(j),Z(j)));
                %end
                
                %Weight fiber
                %mat = double(trans)*double(mat);

                %Add fiber to fiber matrix
                fdt_matrix_weighted.img = fdt_matrix_weighted.img + double(mat);
              
                clear mat fdt_mat fibweight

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
end
