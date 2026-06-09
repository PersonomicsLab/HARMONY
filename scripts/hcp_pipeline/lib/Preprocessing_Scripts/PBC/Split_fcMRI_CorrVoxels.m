function [numvoxels] = Split_fcMRI_CorrVoxels(dir,hemispheresSTRING,results,SeedMask)
%Create image of path distribution for all voxels in seed mask

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    for h = 1:length(hemispheres(:,1))
        h
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        voximage = niigzopen([dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) '_' SeedMask '_ROI']);

        dims = size(voximage.img);
        voximage.hdr.dime.datatype = 16;
        voximage.img = zeros(dims(1),dims(2),dims(3));

        voxeldir= [resultdir '/CorrVoxels'];
        Seeds = voximage;
        Seedsind = find(Seeds.img>0);
        [X Y Z] = ind2sub(size(Seeds.img),Seedsind);

        %Determine the number of images to be generated
        numvoxels = length(X);

        %Get coordinates from surface


        fdt_matrix = load([resultdir '/fcMRI_matrix2_3mmROIs_rho']);
        fdt_matrix = fdt_matrix.ROI_matrix;

        %For each voxel create an image of its targets
        for i=1:numvoxels

            %Voxel path distribution
            voxfdt = fdt_matrix(i,:);

            %Prepare header for new image
            newimage = voximage;
            newimg = voximage.img;

            %Populate volume with path distribution values
            for n=1:length(X)
                newimg(X(n),Y(n),Z(n)) = voxfdt(n);
            end

            %Create and save image
            newimage.img = newimg;
            voxname = [voxeldir '/Voxel' num2str(i) '__' num2str(X(i)-1) '_' num2str(Y(i)-1) '_' num2str(Z(i)-1)];
            niigzsave(newimage, voxname);

            clear voxname
            clear voxfdt
            clear newimage newimg
            clear fdt_matrix
           
        end
    end
end