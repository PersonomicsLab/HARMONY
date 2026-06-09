function [newimage] = pathsums(varargin)

%Sum the total number of paths from each seed voxel

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
    
for h = 1:length(hemispheres(:,1))
%for h = 1
    
    resultdir = [dir 'ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_pd'];

    %Read in coordinates and fdt matrices
    fdt_matrix = niigzopen([resultdir '/fdt_matrix2']);
    coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
    seedroi = niigzopen([dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_ROI']);
    
    newfdt = fdt_matrix.img;
    newcoords = coords.img;

    pathsums = zeros(length(newfdt(:,1)),1);
    
    for i = 1:length(pathsums)
        
        pathsums(i) = sum(newfdt(i,:));
    
    end
    
    %Get coordinates from surface
    X = newcoords(:,1);
    Y = newcoords(:,2);
    Z = newcoords(:,3);
    
    %Build new volume using path sums for each seed
    newimage = seedroi;
    newimage.img = zeros(size(seedroi.img));
    numseedvoxels = length(X);
        
    for i = 1:numseedvoxels
        
        newimage.img(X(i)+1,Y(i)+1,Z(i)+1) = pathsums(i);
         
    end
            
    %Create and save image
    newimagename = [resultdir '/pathsums'];
    niigzsave(newimage, newimagename);
    
end        
end