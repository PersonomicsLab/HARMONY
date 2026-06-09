function [smoothfdt] = recombine_fdt_batch(dir)
%Create image of path distribution for all voxels in seed mask

    hemispheres = ['L';'R'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject3/';
    
    for h = 1:length(hemispheres(:,1))
        h
        %Read in fdt_matrix2, coords and tract_space_coords_for_fdt_matrix2
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd'];
        inputdir= [resultdir '/SmoothedVoxels2'];
        coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
        tract_coords = niigzopen([resultdir '/tract_space_coords_for_fdt_matrix2']);
        fdt_matrix = niigzopen([resultdir '/fdt_matrix2']);
        
        smoothfdt = fdt_matrix;
        newfdt = zeros(size(fdt_matrix.img));    
        
        %Get coordinates from surface
        X = coords.img(:,1);
        Y = coords.img(:,2);
        Z = coords.img(:,3);

        Xtract = tract_coords.img(:,1);
        Ytract = tract_coords.img(:,2);
        Ztract = tract_coords.img(:,3);
           
        numseedvoxels = length(X);
        numtractvoxels = length(Xtract);
        
        for i = 1:numseedvoxels
            i
            voximage = niigzopen([inputdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i))]);
            voximg = voximage.img;
            
            for j = 1:numtractvoxels
                
                newfdt(i,j) = voximg(Xtract(j)+1,Ytract(j)+1,Ztract(j)+1);
            
            end
            
            clear voximage voximg
        
        end
        
        
        smoothfdt.img = newfdt;
        smoothfdtname = [resultdir '/sfdt_matrix2'];
        %save(smoothfdtname,'smoothfdt','-v7.3');
        niigzsave(smoothfdt,smoothfdtname)
    end
end
