function [numclusters] = ROI_of_fdt_matrix2(dir,hemispheresSTRING,results,ROI)

   %Read in fdt_matrix2, coords_for_fdt_matrix2, reord_mask_Parcellation,
   %and tract_space_coords_for_fdt_matrix2
   
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end

    directindirect = {'direct' 'indirect'};

    for h = 1:length(hemispheres(:,1))
        h
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

        roi = niigzopen([dir '/ForFreeSurfer/ROIs/' ROI]); 
        roi.hdr.dime.datatype = 16;
        coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);

        tract_coords = niigzopen([resultdir '/tract_space_coords_for_fdt_matrix2']);

        Xtract = tract_coords.img(:,1);
        Ytract = tract_coords.img(:,2);
        Ztract = tract_coords.img(:,3);

        for di = 1:length(directindirect(1,:))
            di

            fdt_matrix = niigzopen([resultdir '/fdt_matrix2_' char(directindirect(1,di))]);

            roi_ind = find(roi.img>0);
            [X,Y,Z] = ind2sub(size(roi.img),roi_ind);
            roi_coords = [X-1,Y-1,Z-1];

            for j=1:length(roi_coords)
                for k=1:length(coords.img)
                    if isequal(coords.img(k,:),roi_coords(j,:));
                        ind(j)=k;
                    else
                    end
                end
            end
            sumroi = zeros(1,length(fdt_matrix.img(1,:)));
            for m=1:length(ind)
                m
                sumroi = sumroi + double(fdt_matrix.img(ind(m),:));
            end

            sumimage = roi;
            sumimage.img = zeros(size(roi.img,1),size(roi.img,2),size(roi.img,3));

            for n=1:length(sumroi)
                sumimage.img(Xtract(n)+1,Ytract(n)+1,Ztract(n)+1) = sumroi(n);
            end
            sumname = [resultdir '/' ROI '_' char(directindirect(1,di)) '_forward_Results'];
            niigzsave(sumimage, sumname);

            
            sumroi = zeros(1,length(fdt_matrix.img(1,:)));
            for m=1:length(ind)
                sumroi = sumroi + double(fdt_matrix.img(:,ind(m)))';
            end

            sumimage = roi;
            sumimage.img = zeros(size(roi.img,1),size(roi.img,2),size(roi.img,3));

            for n=1:length(sumroi)
                sumimage.img(Xtract(n)+1,Ytract(n)+1,Ztract(n)+1) = sumroi(n);
            end
            sumname = [resultdir '/' ROI '_' char(directindirect(1,di)) '_inverse_Results'];
            niigzsave(sumimage, sumname);

            clear fdt_matrix ind 

        end
    end
end