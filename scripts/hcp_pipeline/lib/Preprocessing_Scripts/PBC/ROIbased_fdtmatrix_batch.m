function [ROI_matrix] = ROIbased_fdtmatrix_batch(dir)

    %Find the voxels in the mask which intersect with the input ROIs

    hemispheres = ['L';'R'];
    %hemispheres = ['L'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1/';

    for h = 1:length(hemispheres(:,1))
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd'];

        %Read in coordinates and fdt matrices
        fdt_matrix = niigzopen([resultdir '/sfdt_matrix' num2str(2) '_rho']);
        coords = load([resultdir '/newROI_mask_intersect_coords_3mm_mat2']);

        fdt = fdt_matrix.img;
        %fdt = fdt_matrix.rhomat.img;
        SOIs = coords.SOIs;
        ROI_matrix = zeros(length(SOIs),length(fdt(1,:)));

        for i = 1:length(SOIs)

            if SOIs(i,9)~=0

                %Initiate vector to average 
                avgfdt = zeros(size(fdt(1,:)));

                %Find out how many neighboring seeds there are to unmatched ROI
                numneighbors = length(find(SOIs(i,8:length(SOIs(1,:)))>0));

                %Calculate average
                for n = 1:numneighbors
                    avgfdt = avgfdt + double(fdt(SOIs(i,7+n),:)); 
                end
                avgfdt = avgfdt/numneighbors;

                ROI_matrix(i,:) = avgfdt;
                clear numneighbors

            else

                ROI_matrix(i,:) = fdt(SOIs(i,8),:);

            end

        end

        squareROI_matrix = zeros(length(SOIs),length(SOIs));

        for i = 1:length(SOIs)

            if SOIs(i,9)~=0

                %Initiate vector to average 
                avgfdtcol = zeros(size(ROI_matrix(:,1)));

                %Find out how many neighboring seeds there are to unmatched ROI
                numneighborscol = length(find(SOIs(i,8:length(SOIs(1,:)))>0));

                %Calculate average
                for n = 1:numneighborscol
                    avgfdtcol = avgfdtcol + double(ROI_matrix(:,(SOIs(i,7+n)))); 
                end
                avgfdtcol = avgfdtcol/numneighborscol;

                squareROI_matrix(:,i) = avgfdtcol;
                clear numneighborscol

            else

                squareROI_matrix(:,i) = ROI_matrix(:,SOIs(i,8));

            end

        end

        %ROI_matrixname = '/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results/newROI_fdt_matrix1';
        %save(ROI_matrixname,'ROI_matrix');
        squareROI_matrixname = [resultdir '/sfdt_matrix2_3mmROIs_rho'];
        save(squareROI_matrixname,'squareROI_matrix','-v7.3');
    end
end
    


