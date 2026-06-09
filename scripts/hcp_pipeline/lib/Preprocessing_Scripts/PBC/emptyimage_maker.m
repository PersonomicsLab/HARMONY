function [image] = emptyimage_maker(varargin)

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
for h = 1:length(hemispheres(:,1))

    resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd/1'];

    %Read in coordinates and fdt matrices
    %fdt_matrix = load([resultdir '/normfdt_matrix1']);
    fdt_matrix = niigzopen([resultdir '/fdt_matrix2']);
    coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
    baseimage = niigzopen([dir '/ForFreeSurfer/PC_Subject13']);    
    
    count = 1;
    index = 0;
    for i = 1:length(fdt_matrix.img(:,1))
        
        %empty = find(fdt_matrix.newfdt.img(i,:)>0);
        
        empty = find(fdt_matrix.img(i,:)>0);
        if isempty(empty)
            index(count) = i;
            count = count + 1
        else
        end
    end

    X = coords.img(:,1);
    Y = coords.img(:,2);
    Z = coords.img(:,3);
    
    image = baseimage;
    image.img = zeros(size(image.img));
    
    for n=1:length(index)
        image.img(X(index(n))+1,Y(index(n))+1,Z(index(n))+1) = 1;
    end
    
    
    imagename =  [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd/ZeroSeeds'];    
    niigzsave(image,imagename);
    
end
end