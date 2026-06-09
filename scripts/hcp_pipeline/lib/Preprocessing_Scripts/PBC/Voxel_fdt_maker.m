function [numvoxels] = Voxel_fdt_maker(varargin)
%Create image of path distribution for all voxels in seed mask

    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
    
    for h = 1:length(hemispheres(:,1))

        resultdir = [dir 'ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results_pd/'];
        voxeldir= [resultdir 'Voxels'];
        mkdir(voxeldir)

       %Read in fdt_matrix2 and tract_space_coords_for_fdt_matrix2

        fdt_matrix = niigzopen([resultdir 'normfdt_matrix1']);
        fdt = fdt_matrix.img;
        coords = niigzopen([resultdir 'coords_for_fdt_matrix1']);
        ParcellationFile = niigzopen([resultdir 'lookup_tractspace_fdt_matrix2']);

        %Determine the number of images to be generated
        numvoxels = length(coords.img);
        %numvoxels = 2;

        %Get coordinates from surface
        X = coords.img(:,1);
        Y = coords.img(:,2);
        Z = coords.img(:,3);

        voximage = ParcellationFile;
        dims = size(voximage.img);
        voximage.img = zeros(dims(1),dims(2),dims(3));

        %For each voxel create an image of its targets
        for i=1:numvoxels

            %Voxel path distribution
            voxfdt = fdt(i,:);

            %Prepare header for new image
            newimage = voximage;
            newimg = voximage.img;

            %Populate volume with path distribution values
            for n=1:length(coords.img)
                newimg(X(n)+1,Y(n)+1,Z(n)+1) = voxfdt(n);
            end

            %Create and save image
            newimage.img = newimg;
            voxname = [voxeldir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i))];
            niigzsave(newimage, voxname);

            clear voxname
            clear voxfdt
            clear newimage newimg
        end
    end
end
