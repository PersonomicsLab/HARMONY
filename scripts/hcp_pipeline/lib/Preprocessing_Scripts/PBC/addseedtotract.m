function [newfdt] = addseedtotract(varargin)
%Add the seed voxels which are missing from the tractspace back to the
%tractspace

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
    
for h = 1:length(hemispheres(:,1))

    resultdir = [dir 'ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results/'];

    %Read in coordinates and fdt matrices
    seedspace = niigzopen([resultdir 'coords_for_fdt_matrix1']);
    tractspace = niigzopen([resultdir 'tract_space_coords_for_fdt_matrix2']);
    fdt_matrix1 = niigzopen([resultdir 'normfdt_matrix1']);
    fdt_matrix2 = niigzopen([resultdir 'normfdt_matrix2']);


    fdt1 = fdt_matrix1.img;
    fdt2 = fdt_matrix2.img;
    seedcoord = seedspace.img;
    tractcoord = tractspace.img;
        
    %Match seed coordinates to tract coordinates
    ind = zeros(length(seedcoord),1);

    for j=1:length(seedcoord)
        j
        for k=1:length(tractcoord)
            if isequal(seedcoord(j,:),tractcoord(k,:));
                ind(j)=k;
            else
            end
        end
    end


    %Take seeds which have no match in tract space and add them to tract space
    newtractcoord = zeros(length(tractcoord(:,1)) + length(find(ind==0)),length(tractcoord(1,:)));
    newfdt2 = zeros(length(fdt2(:,1)),length(fdt2(1,:)) + length(find(ind==0)));
    newfdt2(1:length(fdt2(:,1)),1:length(fdt2(1,:))) = fdt2;
    newtractcoord(1:length(tractcoord(:,1)),1:length(tractcoord(1,:))) = tractcoord(1:length(tractcoord(:,1)),1:3);


    count = 1;
    for i=1:length(ind)
        i
        if ind(i) == 0
            newfdt2(:,length(fdt2(1,:)) + count) = fdt1(:,i);
            newtractcoord(length(tractcoord(:,1)) + count,1:3) = seedcoord(i,:);
            count = count + 1;
        else
        end
    end

    newfdt = fdt_matrix2;
    newfdt.img = newfdt2;
    newcoord = tractspace;
    newcoord.img = newtractcoord;

    newfdt.hdr.dime.dim(2) = length(newfdt.img(:,1));
    newfdt.hdr.dime.dim(3) = length(newfdt.img(1,:));
    newcoord.hdr.dime.dim(2) = length(newcoord.img(:,1));
    newfdtname = [resultdir '/addnormfdt_matrix2'];
    newcoordname = [resultdir '/addtract_space_coords_for_fdt_matrix2'];
    save(newfdtname,'newfdt','-v7.3'); 
    save(newcoordname,'newcoord','-v7.3');
end
end
