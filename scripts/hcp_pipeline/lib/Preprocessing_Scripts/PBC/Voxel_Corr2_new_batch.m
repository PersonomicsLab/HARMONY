function [numvoxels] = Voxel_Corr2_new_batch(dir,hemispheresSTRING,results)
%Create image of path distribution for all voxels in seed mask

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    %matricies = ['f';'i';'fi'];
    matricies = ['f';'i'];

    directindirect = {'direct' 'indirect'};

    for h = 1:length(hemispheres(:,1))
        h
        for di = 1:length(directindirect(1,:))
            di
            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
            voximage = niigzopen([resultdir '/lookup_tractspace_fdt_matrix2']);

            dims = size(voximage.img);
            voximage.hdr.dime.datatype = 16;
            voximage.img = zeros(dims(1),dims(2),dims(3));

            for m = 1:length(matricies(:,1))
                m
                voxeldir= [resultdir '/CorrVoxels' matricies(m,:) '_' char(directindirect(1,di))];
                coords = niigzopen([resultdir '/scoords_for_fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))]);
                tract_coords = niigzopen([resultdir '/scoords_for_fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))]);

                Xtract = tract_coords.img(:,1);
                Ytract = tract_coords.img(:,2);
                Ztract = tract_coords.img(:,3);


                %Determine the number of images to be generated
                numvoxels = length(coords.img);

                %Get coordinates from surface
                X = coords.img(:,1);
                Y = coords.img(:,2);         
                Z = coords.img(:,3);


                fdt_matrix = niigzopen([resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di)) '_rho']);

                %For each voxel create an image of its targets
                for i=1:numvoxels

                    %Voxel path distribution
                    voxfdt = fdt_matrix.img(i,:);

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
                clear fdt_matrix
            end
        end
    end
end