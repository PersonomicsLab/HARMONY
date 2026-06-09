function [ROI_matrix] = ROIbased_fdtmatrix_new_batch(dir,hemispheresSTRING,results)

    %Find the voxels in the mask which intersect with the input ROIs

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

            for m = 1:length(matricies(:,1))
                m

                %Read in coordinates and fdt matrices
                fdt_matrix = niigzopen([resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di)) '_rho']);
                coords = load([resultdir '/newROI_mask_intersect_coords_3mm_mat2' matricies(m,:) '_' char(directindirect(1,di))]);
                SOIs = coords.SOIs;

                ROI_matrix = zeros(length(SOIs),length(fdt_matrix.img(1,:)));

                for i = 1:length(SOIs)

                    if SOIs(i,9)~=0

                        %Initiate vector to average 
                        avgfdt = zeros(size(fdt_matrix.img(1,:)));

                        %Find out how many neighboring seeds there are to unmatched ROI
                        numneighbors = length(find(SOIs(i,8:length(SOIs(1,:)))>0));

                        %Calculate average
                        for n = 1:numneighbors
                            avgfdt = avgfdt + double(fdt_matrix.img(SOIs(i,7+n),:)); 
                        end
                        avgfdt = avgfdt/numneighbors;

                        ROI_matrix(i,:) = avgfdt;
                        clear numneighbors

                    else

                        ROI_matrix(i,:) = fdt_matrix.img(SOIs(i,8),:);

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

                ROI_matrix = squareROI_matrix;


                ROI_matrixname = [resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di)) '_3mmROIs_rho'];
                save(ROI_matrixname,'ROI_matrix','-v7.3');
                clear ROI_matrix avgfdt fdt_matrix

                %Read in coordinates and fdt matrices
                fdt_matrix = niigzopen([resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))]);
                coords = load([resultdir '/newROI_mask_intersect_coords_3mm_mat2' matricies(m,:) '_' char(directindirect(1,di))]);
                SOIs = coords.SOIs;

                ROI_matrix = zeros(length(SOIs),length(fdt_matrix.img(1,:)));

                for i = 1:length(SOIs)

                    if SOIs(i,9)~=0

                        %Initiate vector to average 
                        avgfdt = zeros(size(fdt_matrix.img(1,:)));

                        %Find out how many neighboring seeds there are to unmatched ROI
                        numneighbors = length(find(SOIs(i,8:length(SOIs(1,:)))>0));

                        %Calculate average
                        for n = 1:numneighbors
                            avgfdt = avgfdt + double(fdt_matrix.img(SOIs(i,7+n),:)); 
                        end
                        avgfdt = avgfdt/numneighbors;

                        ROI_matrix(i,:) = avgfdt;
                        clear numneighbors

                    else

                        ROI_matrix(i,:) = fdt_matrix.img(SOIs(i,8),:);

                    end

                end
                
                ROI_matrixname = [resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di)) '_3mmROIs_allcol'];
                save(ROI_matrixname,'ROI_matrix','-v7.3');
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

                ROI_matrix = squareROI_matrix;


                ROI_matrixname = [resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di)) '_3mmROIs'];
                save(ROI_matrixname,'ROI_matrix','-v7.3');
                clear ROI_matrix avgfdt fdt_matrix
            end
        end
    end
end
    


