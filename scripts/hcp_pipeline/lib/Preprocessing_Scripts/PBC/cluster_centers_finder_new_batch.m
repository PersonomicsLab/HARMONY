function [centers_fdt] = cluster_centers_finder_new_batch(subdir,hemispheresSTRING,subject,results,gradient,data)
    %Use the fcAreas_peak2dfp to find peaks in gradients and extract these for
    %use as initial centers for kmeans clustering

    peak_sigma=2.55; %Also could use 2.55
    area_sigma=1.28;
    maxInd=1000;
    minPeakZ=.9;
    minDist=10;
    maskPercentage=.95;
    maskValue=.86;
    maxRadius=12;
    extras=0;
    visuals=1;
    distanceweight = 0.2;


    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end


    for h = 1:length(hemispheres(:,1))

       hemi = hemispheres(h,:);
       resultdir = [subdir '/ForFreeSurfer/Results/' hemi results]; 
       gradient = load([resultdir '/' gradient]);
       load(['/media/1TB/Connectome_Project/CommonFiles/' hemi '_mask_init.mat'], 'current_Zi_mask');
       load([resultdir '/' hemi '_full_3mm_intM_border.mat'], 'node_atlas')
       dist_matrix = ['/media/1TB/Connectome_Project/CommonFiles/' hemi '_normdistance_matrix.mat'];

       input_matrix = gradient.dtiEdges;

       %Interpolate input matrix to a higher resolution
       switch hemi

            case 'L'

                [X Y] = meshgrid(-73:1:74,-54:1:54);
                [xi yi] = meshgrid(-73:1/3:74,-54:1/3:54);


            case 'R'

                [X Y] = meshgrid(-73:1:74,-56:1:56);
                [xi yi] = meshgrid(-73:1/3:74,-56:1/3:56);

       end
       current_Zi = griddata(double(X),double(Y),double(input_matrix),xi,yi,'cubic');

       %Run peak finder
       [func_blobs,func_blob_cores,func_blob_borders,func_blob_points]=fcAreas_peak2dfp(1-current_Zi,peak_sigma,area_sigma,maxInd,minPeakZ,minDist,current_Zi_mask,maskPercentage,maskValue,maxRadius,extras,visuals);

       %Place peaks on high resolution grid
       centers = zeros(size(current_Zi));
       for i=1:length(func_blob_points)
            centers(func_blob_points(i,1),func_blob_points(i,2))=1;
       end

       %Dilate image for interpolation back to lower resolution
       SE = strel('square',3);
       centers_dilate = imdilate(centers,SE);

       %Interpolate back to low resolution
       centers_low = griddata(double(xi),double(yi),double(centers_dilate),X,Y,'cubic');

       %Find coordinates of the peaks
       index = find(centers_low>0);
       [ysub xsub] = ind2sub(size(centers_low),index);
       subs = [xsub ysub];

       %Match coordinates to node atlas
       distindex = zeros(length(subs(:,1)),3);

       for i=1:length(subs(:,1))

           distance = sqrt((subs(i,1) - node_atlas(:,1)).^2 + (subs(i,2) - node_atlas(:,2)).^2);
           mindist = min(distance);
           distind = find(distance==mindist);

           distindex(i,1:length(distind)) = distind;

       end

       %Load fdt matrix
       fdt_matrix = load([resultdir '/' data]);  
       fdt_mat = fdt_matrix.ROI_matrix;

       %Add distance weighting
       load(dist_matrix,'distmat');

       fdt = sqrt((1-distanceweight)*(fdt_mat).^2 + distanceweight*(distmat).^2);

       %Extract centers from fdt matrix
       centers_fdt = zeros(length(distindex),length(fdt(1,:)));

       for i = 1:length(distindex)

            %If center is close to multiple fdt positions than average fdt
            %values
            if distindex(i,2)~=0

                %Initiate vector to average 
                avgfdt = zeros(size(fdt(1,:)));

                %Find out how many neighboring seeds there are to unmatched
                %center
                numneighbors = length(find(distindex(i,1:length(distindex(1,:)))>0));

                %Calculate average
                for n = 1:numneighbors
                    avgfdt = avgfdt + double(fdt(distindex(i,n),:)); 
                end
                avgfdt = avgfdt/numneighbors;

                centers_fdt(i,:) = avgfdt;
                clear numneighbors

            else

                centers_fdt(i,:) = fdt(distindex(i,1),:);

            end

       end

       centersname = [resultdir '/centers_' num2str(length(centers_fdt(:,1))) '_' num2str(peak_sigma) '_' data];
       save(centersname,'centers_fdt')

       %Calculate kmeans based on these centers
       [IDX Centroid] = kmeans(fdt,[],'start',centers_fdt);

       %Create image of kmeans output
       baseimage = niigzopen([subdir '/ForFreeSurfer/' subject '3']);
       coords = load([resultdir '/Midthickness_IJKfromXYZ_3mm.mat']);
       coords.SOIs = coords.IJK;
       image = baseimage;
       image.img = zeros(size(image.img));
       matimage = zeros(max(node_atlas(:,2))+1,max(node_atlas(:,1))+1);
       X = coords.SOIs(:,1);
       Y = coords.SOIs(:,2);    
       Z = coords.SOIs(:,3);


       for n=1:length(IDX)
            image.img(X(n)+1,Y(n)+1,Z(n)+1) = IDX(n);
            matimage(node_atlas(n,2),node_atlas(n,1)) = IDX(n);
       end

       imagename =  [resultdir '/kmeans_init' num2str(length(centers_fdt(:,1))) '_' num2str(peak_sigma) '_' data];
       matimagename = [resultdir '/kmeans_init' num2str(length(centers_fdt(:,1))) '_' num2str(peak_sigma) '_' data];
       centroidlocname = [resultdir '/centroid_kmeans_init' num2str(length(centers_fdt(:,1))) '_' num2str(peak_sigma) '_' data];
       unix(['echo ' num2str(length(centers_fdt(:,1))) '_' num2str(peak_sigma) ' > ' resultdir '/kmeans.txt']);
       niigzsave(image,imagename);
       save(matimagename,'matimage');
       save(centroidlocname,'Centroid');
    end
end   
   
   