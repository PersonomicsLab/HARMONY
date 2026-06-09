function [fdt_matrix_indirect] = indirect_connector(varargin)
%Add inirect connections to direct connections between voxels
    
    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))
    %for h = 2
        
        %Read in fdt matrix
        startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new'];
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new_indirect'];

        fdt_matrix = niigzopen([startdir '/fdt_matrix2']);
        
        fdt_matrix_indirect = fdt_matrix;
        fdt_matrix_indirect.img = zeros(size(fdt_matrix.img));
        
        disp('done loading')
        
        %Add indirect connections to direct connections with weighting
        for i = 1:length(fdt_matrix.img(:,1))
            i
            %for c = 1:m
                
            directrow = double(fdt_matrix.img(i,:));
            maxdrow = max(directrow);
            indirectrow = zeros(1,length(directrow));
            %indirectrow = zeros(length(directrow),1);
            tic;
            rowweight = directrow/maxdrow;
            for j = 1:length(directrow(1,:))
                
               indirectrow = double(rowweight(j))*double(fdt_matrix.img(j,:))+indirectrow;
               %indirectrow = double(rowweight(j))*double(fdt_matrix.img(j,:))'+indirectrow;
                
            end
            toc;
            indirectrow = indirectrow - double(rowweight(i))*double(fdt_matrix.img(i,:));
            %indirectrow = indirectrow - double(rowweight(i))*double(fdt_matrix.img(i,:))';
            
            fdt_matrix_indirect.img(i,:) = double(fdt_matrix.img(i,:)) + indirectrow;
            %fdt_matrix_indirect.img(:,i) = double(fdt_matrix.img(i,:))' + indirectrow;
            %end        
        
        
        end
        
        fdt_matrix_indirec.img = fdt_matrix_indirect.img'; %Necessary if adding data as columns
        
        %Save final matrix including indirect connections
        fdtindirectmatname = [resultdir '/fdt_matrix2'];
        niigzsave(fdt_matrix_indirect,fdtindirectmatname);
       
    end

end
