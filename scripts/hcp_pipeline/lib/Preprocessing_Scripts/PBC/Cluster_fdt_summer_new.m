function [numclusters] = Cluster_fdt_summer_new(varargin)

   %Read in fdt_matrix2, coords_for_fdt_matrix2, reord_mask_Parcellation,
   %and tract_space_coords_for_fdt_matrix2

 
hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';

%for h = 1:length(hemispheres(:,1))
for h = 1
    
    startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd_new_indirect/'];
    fdt_matrix = niigzopen([startdir 'fdt_matrix2']);
    fdt = fdt_matrix.img;
    coords_for_fdt_matrix2 = niigzopen([startdir 'coords_for_fdt_matrix2']);
    fdt_coords = coords_for_fdt_matrix2.img;
    tract_coords = niigzopen([startdir '/tract_space_coords_for_fdt_matrix2']);
    ParcellationFile = niigzopen([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined/finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho.mat']);
    clusters = ParcellationFile.img;
    clusterdir = [startdir '/ClusterImages_Sum'];
    metricdir = [startdir '/ClusterImages_Sum_metric'];
    mkdir(clusterdir)
    mkdir(metricdir)

    %Determine the number of clusters to be processed
    if nargin<1
        numclusters = max(max(max(clusters)));
    else
        numclusters = varargin{1};
    end
    
    %For each cluster find the sum of path distribution and create an
    %image representing it
    for i=1:numclusters
        i
        %Identify cluster coordinates from parcellation
        cluster = find(clusters==i);
        [X,Y,Z] = ind2sub(size(clusters),cluster);
        cluster_coords = [X-1,Y-1,Z-1];
        
        %Match cluster coordinates to fdt coordinates
        for j=1:length(cluster_coords)
            for k=1:length(fdt_coords(:,1))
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
        image = ParcellationFile;
        image.img = zeros(size(image.img));
        Xtract = tract_coords.img(:,1);
        Ytract = tract_coords.img(:,2);
        Ztract = tract_coords.img(:,3);
   
        for n=1:length(Xtract)
            image.img(Xtract(n)+1,Ytract(n)+1,Ztract(n)+1) = sumcluster(n);
        end

        sumname = [clusterdir '/Cluster' num2str(i)];
        niigzsave(image, sumname);
        unix(['caret_command -volume-map-to-surface ' dir '/ForFreeSurfer/Human.PC_Subject1.' hemispheres(h,:) '.white.Fiducial.coord ' dir 'ForFreeSurfer/Human.PC_Subject1.' hemispheres(h,:) '.sphere.73730.topo ' metricdir '/Cluster' num2str(i) '.metric ' metricdir '/Cluster' num2str(i) '.metric METRIC_AVERAGE_NODES ' clusterdir '/Cluster' num2str(i) '.nii.gz']); 

        clear ind
        clear sumcluster
        clear sumname
        clear X Y Z Xtract Ytract Ztract
        clear sumimage suming
        clear cluster cluster_coords
    end
end
