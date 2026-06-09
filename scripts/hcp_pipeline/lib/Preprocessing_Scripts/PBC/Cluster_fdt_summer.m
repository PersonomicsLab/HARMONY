function [numclusters] = Cluster_fdt_summer(varargin)

   %Read in fdt_matrix2, coords_for_fdt_matrix2, reord_mask_Parcellation,
   %and tract_space_coords_for_fdt_matrix2
   
    fdt_matrix2 = niigzopen('fdt_matrix2');
    fdt = fdt_matrix2.img;
    coords_for_fdt_matrix2 = niigzopen('coords_for_fdt_matrix2');
    fdt_coords = coords_for_fdt_matrix2.img;
    ParcellationFile = niigzopen('../R_FreeSurferWhiteMatterSurface3_Parcellation_M1_K_c0_210');
    clusters = ParcellationFile.img;
    tract_coords = niigzopen('tract_space_coords_for_fdt_matrix2');
    
    %Determine the number of clusters to be processed
    if nargin<1
        numclusters = max(max(max(clusters)));
    else
        numclusters = varargin{1};
    end
    
    %For each cluster find the sum of path distribution and create an
    %image representing it
    for i=1:numclusters
        
        %Identify cluster coordinates from parcellation
        cluster = find(clusters==i);
        [X,Y,Z] = ind2sub(size(clusters),cluster);
        cluster_coords = [X-1,Y-1,Z-1];
        
        %Match cluster coordinates to fdt coordinates
        for j=1:length(cluster_coords)
            for k=1:length(fdt_coords)
                if isequal(fdt_coords(k,:),cluster_coords(j,:));
                    ind(j)=k;
                else
                end
            end
        end
        
        %Add up path distributions from all coordinates in cluster
        %sumcluster = zeros(1,length(ind));
        sumcluster = zeros(1,length(fdt(1,:)));
        for m=1:length(ind)
            sumcluster = sumcluster + double(fdt(ind(m),:));
        end
        
        %Create image of summed path distributions
        sumimage = ParcellationFile;
        sumimage.img = zeros(58,85,85);
        sumimg = sumimage.img;
        Xtract = tract_coords.img(:,1);
        Ytract = tract_coords.img(:,2);
        Ztract = tract_coords.img(:,3);
        
        for n=1:length(sumcluster)
            sumimg(Xtract(n)+1,Ytract(n)+1,Ztract(n)+1) = sumcluster(n);
        end
        sumimage.img = sumimg;
        sumname = ['Cluster' num2str(i)];
        niigzsave(sumimage, sumname);
        
        clear ind
        clear sumcluster
        clear sumname
        clear X Y Z Xtract Ytract Ztract
        clear sumimage suming
        clear cluster cluster_coords
    end
end
