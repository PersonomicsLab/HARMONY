function [fdt_matrix_indirect] = indirect_connector_new_batch(dir,hemispheresSTRING,results)
%Add inirect connections to direct connections between voxels
    
    numsteps=1;
    
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    matlabpool open 6
    for h = 1:length(hemispheres(:,1))
        
        h
        
        %Read in fdt matrix
        startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

        fdt_matrix = niigzopen([startdir '/fdt_matrix2_direct']);
        
        disp('done loading')
        
        
        %Add indirect connections to direct connections with weighting
        rowweights = zeros(size(fdt_matrix.img));
        for i = 1:length(fdt_matrix.img(:,1))
            
            maxdrow = max(fdt_matrix.img(i,:));
            rowweights(i,:) = fdt_matrix.img(i,:)/maxdrow;
        
        end
        
        fdt_matrix_indirect_img = zeros(size(fdt_matrix.img));    
        parfor i = 1:length(fdt_matrix.img(:,1))
            i
            indirectrow = zeros(1,length(fdt_matrix.img(1,:)));
            p = numsteps;
            
            
            indirectrow = indirect_calc(rowweights(i,:),p,fdt_matrix.img,rowweights,indirectrow);
          
            indirectrow = indirectrow - double(rowweights(i,i))*double(fdt_matrix.img(i,:));
            
            fdt_matrix_indirect_img(i,:) = double(fdt_matrix.img(i,:)) + indirectrow;    
        
        end

        
        %Save final matrix including indirect connections
        fdt_matrix_indirect = fdt_matrix;
        fdt_matrix_indirect.img= fdt_matrix_indirect_img;
        fdtindirectmatname = [resultdir '/fdt_matrix2_indirect'];
        niigzsave(fdt_matrix_indirect,fdtindirectmatname);
       
    end

end
%------------------------------------------------------------------
function [indirectrow] = indirect_calc(rowweight,p,fdt_matrix,rowweights,indirectrow)

            ind = find(rowweight>0);
            for j = 1:length(ind)
                
                if p==1
                    indirectrow = double(rowweight(ind(j)))*double(fdt_matrix(ind(j),:))+indirectrow;
                else
                    indirectrow = indirect_calc(rowweight(j)*rowweights(ind(j),:),p-1,fdt_matrix,rowweights,indirectrow);
                end 
                
            end
end
