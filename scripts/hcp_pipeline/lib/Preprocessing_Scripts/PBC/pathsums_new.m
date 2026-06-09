function [newimage] = pathsums_new(dir,hemispheresSTRING,results)

    %Sum the total number of paths from each seed voxel
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    %results = '_FreeSurferWhiteMatter_Results_volume'; 
    
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    matricies = ['f';'i'];

    for h = 1:length(hemispheres(:,1))
        h
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        voximage = niigzopen([resultdir '/lookup_tractspace_fdt_matrix2']);

        for m = 1:length(matricies(:,1))
            m      
            %Read in coordinates and fdt matrices
            fdt_matrix = niigzopen([resultdir '/fdt_matrix2' matricies(m,:)]);
            coords = niigzopen([resultdir '/scoords_for_fdt_matrix2' matricies(m,:)]);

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
            newimage = voximage;
            newimage.img = zeros(size(voximage.img));
            numseedvoxels = length(X);

            for i = 1:numseedvoxels

                newimage.img(X(i)+1,Y(i)+1,Z(i)+1) = pathsums(i) / 1000000;

            end

            %Create and save image
            newimagename = [resultdir '/pathsums' matricies(m,:)];
            niigzsave(newimage, newimagename);
        end
    end        
end