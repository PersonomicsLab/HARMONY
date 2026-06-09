function [clustermatavg,clustermatbin,clustermattotal] = Clustermatrix(varargin)

   %Read in image of clusters
   
    ParcellationFile = niigzopen('../L_FreeSurferWhiteMatterSurface3_Parcellation_M1_K_c0_200');
    clusters = ParcellationFile.img;
    numclusters = max(max(max(clusters)));
    clustermatavg = zeros(numclusters);
    clustermatbin = zeros(numclusters);
    clustermattotal = zeros(numclusters);
    
    for j = 1:numclusters
        
        sumname = ['Cluster' num2str(j)];
        sumimage = niigzopen(sumname);

    
        %Build matrix of cluster to cluster connectivity strength
        for i = 1:numclusters
            
            %Matrix showing average cluster connectivity strength
            ind = find(clusters==i);
            strength = sum(sumimage.img(ind))/length(ind);
            clustermatavg(j,i) = strength;
           
            
            %Matrix just shows whether clusters connect but
            %not strength of connection
            if (strength>0) %Change threshold to reasonable value
               clustermatbin(j,i) = 1;
            else
               clustermatbin(j,i) = 0;
            end
            
            %Matrix showing total fibers reaching cluster target
            tracttotal = sum(sumimage.img(ind));
            clustermattotal(j,i) = tracttotal;
            
        end
        
        clear sumname sumimage
        clear ind strength
    end
        
        
end
