function [newfdt] = across_voxel_gauss(varargin)
%Average path distributions of neighboring voxels

    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject2/';
    
    for h = 1:length(hemispheres(:,1))
      
        resultdir = [dir 'ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results_pd/'];

        %Read in fdt_matrix2 and tract_space_coords_for_fdt_matrix2
        fdt_matrix = load([resultdir 'smoothnewaddnormfdt_matrix2']);
        fdt = fdt_matrix.smoothfdt.img;
        coordsfile = load([resultdir 'newaddcoords_for_fdt_matrix2']);
            

        coords = coordsfile.newcoords.img;
        newfdt = zeros(size(fdt));
        weight(1) = 0.1564;
        weight(2:7) = 0.1449;
        
            
        for i = 1:length(coords(:,1))
            i 
            for j = 1:7
                    
                neighcoords(j,:) = coords(i,:);
                
            end
            
            %Define neighboring voxels
            neighcoords(2,1) = neighcoords(2,1)+1;
            neighcoords(3,1) = neighcoords(2,1)-1;
            neighcoords(4,2) = neighcoords(2,1)+1;
            neighcoords(5,2) = neighcoords(2,1)-1;
            neighcoords(6,3) = neighcoords(2,1)+1;
            neighcoords(7,3) = neighcoords(2,1)-1;
                
            %Find fdt values of neighboring coordinates and add
            for m=1:length(neighcoords)
                    
                for n=1:length(coords)
                        
                    if isequal(neighcoords(m,:),coords(n,:));
                        newfdt(i,:) = newfdt(i,:) + fdt(n,:)*weight(m);
                    else
                    end
                end
            end
            
            clear neighcoords
            
        end
            
        newfdtname = [resultdir '/gausssmoothnewaddnormfdt_matrix2'];
        save(newfdtname,'newfdt','-v7.3'); 
    end
end
                
            
     