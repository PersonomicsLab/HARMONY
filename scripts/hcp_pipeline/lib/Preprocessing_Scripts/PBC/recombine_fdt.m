function [smoothfdt] = recombine_fdt(varargin)
%Create image of path distribution for all voxels in seed mask

    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject3/';
    
    for h = 1:length(hemispheres(:,1))
        h
        %Read in fdt_matrix2, coords and tract_space_coords_for_fdt_matrix2
        resultdir = [dir 'ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results_pd/'];
        inputdir= [resultdir '/SmoothedVoxels2'];
        coords = load([resultdir '/newaddcoords_for_fdt_matrix2']);
        tract_coords = load([resultdir '/addtract_space_coords_for_fdt_matrix2']);
        fdt_matrix = load([resultdir '/newaddnormfdt_matrix2']);
        
        smoothfdt = fdt_matrix.newfdt;
        newfdt = zeros(size(fdt_matrix.newfdt.img));    
        
        %Get coordinates from surface
        X = coords.newcoords.img(:,1);
        Y = coords.newcoords.img(:,2);
        Z = coords.newcoords.img(:,3);

        Xtract = tract_coords.newcoord.img(:,1);
        Ytract = tract_coords.newcoord.img(:,2);
        Ztract = tract_coords.newcoord.img(:,3);
           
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
        smoothfdtname = [resultdir '/smoothnewaddnormfdt_matrix2'];
        save(smoothfdtname,'smoothfdt','-v7.3');
            
    end
end
