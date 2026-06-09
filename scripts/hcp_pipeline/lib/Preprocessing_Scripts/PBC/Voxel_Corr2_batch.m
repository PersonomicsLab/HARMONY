function [numvoxels] = Voxel_Corr2_batch(dir)
%Create image of path distribution for all voxels in seed mask

    hemispheres = ['L';'R'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
    
    for h = 1:length(hemispheres(:,1))
      

            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd'];
            voxeldir= [resultdir '/CorrVoxels'];
            %mkdir(voxeldir)

           %Read in fdt_matrix2 and tract_space_coords_for_fdt_matrix2

            fdt_matrix = niigzopen([resultdir '/sfdt_matrix2_rho']);
            fdt = fdt_matrix.img;
            coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
            ParcellationFile = niigzopen([resultdir '/lookup_tractspace_fdt_matrix2']);
            tract_coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);

            %Determine the number of images to be generated
            numvoxels = length(coords.img);
            %numvoxels = 2;

            %Get coordinates from surface
            X = coords.img(:,1);
            Y = coords.img(:,2);
            Z = coords.img(:,3);

            Xtract = tract_coords.img(:,1);
            Ytract = tract_coords.img(:,2);
            Ztract = tract_coords.img(:,3);


            voximage = ParcellationFile;
            voximage.hdr.dime.datatype = 16;
            dims = size(voximage.img);
            voximage.img = zeros(dims(1),dims(2),dims(3));

            %For each voxel create an image of its targets
            for i=1:numvoxels
                i
                %Voxel path distribution
                voxfdt = fdt(i,:);

                %Prepare header for new image
                newimage = voximage;
                newimg = voximage.img;

                %Populate volume with path distribution values
                for n=1:length(tract_coords.img)
                    newimg(Xtract(n)+1,Ytract(n)+1,Ztract(n)+1) = voxfdt(n);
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
