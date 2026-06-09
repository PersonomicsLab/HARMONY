function [networkmat] = network_cluster(varargin)
%Build network representing the strength of connectivity of
%each cluster to every other cluster

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';

%for h = 1:length(hemispheres(:,1))
for h = 1
    
    startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho/'];
    clusterimagename = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined/finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho.mat'];
    clusterimagemat = load(clusterimagename);
    clusterimage = niigzopen(clusterimagename);
    
    m = max(clusterimage.img(:));
   
    %Calculate size of each seed cluster and their indices
    for i = 1:m
        
        inds.(['ind' num2str(i)]) = find(clusterimage.img(:)==i);
        indsmat.(['ind' num2str(i)]) = find(clusterimagemat.finalclusters(:)==i);
        sizeclusters(i) = length(find(clusterimage.img(:)==i));
   
    end
    
    %Build network of seeds to targets connectivity
    networkmat = zeros(m);
    for j = 1:m
        j
        clustdir = [startdir num2str(j) '_Results_pd/1/'];
        
        for s = 1:m
       
            if s==j
                networkmat(j,s) = 25000;
            else
                targetclustname = [clustdir 'seeds_to_' num2str(s)];
                targetclust = niigzopen(targetclustname);
            
                networkmat(j,s) = sum(targetclust.img(:))/sizeclusters(j);
            end
            
        end
    
    end
    networkmatname = [startdir '/Network_matrix_diff_pd'];
    save(networkmatname,'networkmat');
    
    
    %Create images showing each clusters target connectivity
    clusterdir = [startdir 'ClusterImages'];
    mkdir(clusterdir);
    for t = 1:m
        t
        netimage = clusterimage;
        netimage.img = zeros(size(netimage.img));
        netimagemat = zeros(size(clusterimagemat.finalclusters));
        
        for p = 1:m
            
            if t==p
                netimage.img(inds.(['ind' num2str(p)])(:)) = -100;
                netimagemat(indsmat.(['ind' num2str(p)])(:)) = -100;
            else
                netimage.img(inds.(['ind' num2str(p)])(:)) = networkmat(t,p);
                netimagemat(indsmat.(['ind' num2str(p)])(:)) = networkmat(t,p);
            end
        end
        
        netimagename = [clusterdir '/Cluster_' num2str(t)];
        niigzsave(netimage,netimagename);
        save(netimagename,'netimagemat');
        
    end
end
end

        
        