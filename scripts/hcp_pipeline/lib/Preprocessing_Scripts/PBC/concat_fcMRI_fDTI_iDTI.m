function [rhomat] = concat_fcMRI_fDTI_iDTI(dir)
%Create weighted four fiber matrix
    
    hemispheres = ['L';'R'];

    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        fcMRIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_Results'];
        fDTIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_pd'];
        iDTIresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd'];
        
        fDTI_matrix2 = niigzopen([fDTIresultdir '/sfdt_matrix2']);
        coords = load([fDTIresultdir '/newROI_mask_intersect_coords_3mm_mat2']);

        SOIs = coords.SOIs;
        ROI_matrix = zeros(length(SOIs),length(fDTI_matrix2.img(1,:)));

        for i = 1:length(SOIs)

            if SOIs(i,9)~=0

                %Initiate vector to average 
                avgfdt = zeros(size(fDTI_matrix2.img(1,:)));

                %Find out how many neighboring seeds there are to unmatched ROI
                numneighbors = length(find(SOIs(i,8:length(SOIs(1,:)))>0));

                %Calculate average
                for n = 1:numneighbors
                    avgfdt = avgfdt + double(fDTI_matrix2.img(SOIs(i,7+n),:)); 
                end
                avgfdt = avgfdt/numneighbors;

                ROI_matrix(i,:) = avgfdt;
                clear numneighbors

            else

                ROI_matrix(i,:) = fDTI_matrix2.img(SOIs(i,8),:);

            end

        end


        ROI_matrixname = [fDTIresultdir '/sfdt_matrix2_3mmROIs'];
        save(ROI_matrixname,'ROI_matrix','-v7.3');
        for k = 1:length(SOIs)
            ROI_matrix(k,:) = (ROI_matrix(k,:) / max(ROI_matrix(k,:)));
        end
        ROI_matrixname = [fDTIresultdir '/nsfdt_matrix2_3mmROIs'];
        save(ROI_matrixname,'ROI_matrix','-v7.3');
        
        clear fDTI_matrix2
        fDTI_matrix2 = ROI_matrix;
        
        
        iDTI_matrix2 = niigzopen([iDTIresultdir '/sfdt_matrix2']);
        SOIs = coords.SOIs;
        ROI_matrix = zeros(length(SOIs),length(iDTI_matrix2.img(1,:)));

        for i = 1:length(SOIs)

            if SOIs(i,9)~=0

                %Initiate vector to average 
                avgfdt = zeros(size(iDTI_matrix2.img(1,:)));

                %Find out how many neighboring seeds there are to unmatched ROI
                numneighbors = length(find(SOIs(i,8:length(SOIs(1,:)))>0));

                %Calculate average
                for n = 1:numneighbors
                    avgfdt = avgfdt + double(iDTI_matrix2.img(SOIs(i,7+n),:)); 
                end
                avgfdt = avgfdt/numneighbors;

                ROI_matrix(i,:) = avgfdt;
                clear numneighbors

            else

                ROI_matrix(i,:) = iDTI_matrix2.img(SOIs(i,8),:);

            end

        end

        ROI_matrixname = [iDTIresultdir '/sfdt_matrix2_3mmROIs'];
        save(ROI_matrixname,'ROI_matrix','-v7.3');
        for k = 1:length(SOIs)
            ROI_matrix(k,:) = (ROI_matrix(k,:) / max(ROI_matrix(k,:)));
        end
        ROI_matrixname = [fDTIresultdir '/nsfdt_matrix2_3mmROIs'];
        save(ROI_matrixname,'ROI_matrix','-v7.3');
        
        clear iDTI_matrix2
        iDTI_matrix2 = ROI_matrix;
        
        clear ROI_matrix coords SOIs avgfdt
        
        fcMRI_matrix2 = load([fcMRIresultdir '/fcMRI_matrix2.mat']);
        
        matrix2 = [fcMRI_matrix2.fcMRI fDTI_matrix2 iDTI_matrix2 ];
        clear fcMRI_matrix2 fDTI_matrix2 iDTI_matrix2
        matrix2name = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined/fcMRI_fDTI_iDTI_Combined_matrix2'];
        save(matrix2name, 'matrix2', '-v7.3');
        
    end

end
