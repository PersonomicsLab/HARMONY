function [SOIs,intmask] = coord_intersect_batch_volROI(dir)

    %Find the voxels in the mask which intersect with the input ROIs

    hemispheres = ['L';'R'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1/';

    for h = 1:length(hemispheres(:,1))
    %for h = 2
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_pd'];
        IJK = load([resultdir '/IJKfromXYZ_3mm']);
        coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
        mask = niigzopen([resultdir '/lookup_tractspace_fdt_matrix2']); 

        targets = single(coords.img);
        ROIs = IJK.IJK;
        SOIs = zeros(length(ROIs),7);
        SOIs(:,4:6) = ROIs(:,1:3);


        %Find target voxel in mask which ROI is closest to
        for i = 1:length(ROIs)

            ROI = ROIs(i,1:3);

            distance = sqrt((ROI(1,1) - targets(:,1)).^2 + (ROI(1,2) - targets(:,2)).^2 + (ROI(1,3) - targets(:,3)).^2);
            mindist = min(distance);

            index = find(distance==mindist)';

            SOIs(i,1:3) = targets(index(1),1:3);

            SOIs(i,7) = mindist;....

            SOIs(i,8:7+length(index)) = index;

        end

        SOIname = [resultdir '/newROI_mask_intersect_coords_3mm_mat2'];
        save(SOIname,'SOIs', '-v7.3');

        %Create image of where ROIs and mask intersect
        intmask = mask; 
        intmaskname = [resultdir '/newROI_mask_intersect_3mm_mat2'];

        intmask.img = zeros(size(intmask.img));

        for i = 1:length(SOIs)

            intmask.img(SOIs(i,1)+1,SOIs(i,2)+1,SOIs(i,3)+1) = 1;

        end

        %intmask.img(SOIs(:,1),SOIs(:,2),SOIs(:,3)) = 1;

        niigzsave(intmask,intmaskname);


    end
end
