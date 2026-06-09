function [newfdt,newcoords] = emptyfdt_remover_batch(dir)

%Find the voxels in fdt_matrix which have no path distribution values
matrix = 'two';
hemispheres = ['L';'R'];
%dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
    
for h = 1:length(hemispheres(:,1))

    resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd'];

    %Read in coordinates and fdt matrices
    %fdt_matrix = load([resultdir '/normfdt_matrix1']);
    fdt_matrix = niigzopen([resultdir '/orig/fdt_matrix2']);
    coords = niigzopen([resultdir '/orig/coords_for_fdt_matrix2']);

    %newfdt = fdt_matrix.newfdt;
    newfdt = fdt_matrix;
    newcoords = coords;
    count = 1;
    
    %Find empty path distributions and build new matrix without them
    
    %for i = 1:length(fdt_matrix.newfdt.img(:,1))
    for i = 1:length(fdt_matrix.img(:,1))
        
        %empty = find(fdt_matrix.newfdt.img(i,:)>0);
        
        empty = find(fdt_matrix.img(i,:)>0);
        if isempty(empty)
            index(count) = i;
            count = count + 1
        else
        end
    end

    switch matrix
    
        case 'one'
            newfdt.img(index,:) = [];
            newfdt.img(:,index) = [];
            newcoords.img(index,:) = [];
        
        case 'two'
            newfdt.img(index,:) = [];
            newcoords.img(index,:) = [];
    end
    
    
    %Save new matrix and coordinates
    newfdt.hdr.dime.dim(2) = length(newfdt.img(:,1));
    newfdt.hdr.dime.dim(3) = length(newfdt.img(1,:));
    newcoords.hdr.dime.dim(2) = length(newcoords.img(:,1));
    newfdtname = [resultdir '/fdt_matrix2'];
    newcoordsname = [resultdir '/coords_for_fdt_matrix2'];
    niigzsave(newfdt, newfdtname)
    niigzsave(newcoords, newcoordsname)
    %save(newfdtname,'newfdt','-v7.3'); 
    %save(newcoordsname,'newcoords','-v7.3');
    clear index
end    
end

