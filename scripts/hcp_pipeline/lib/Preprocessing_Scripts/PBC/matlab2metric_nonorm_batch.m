function [networkmat] = matlab2metric_nonorm_batch(varargin)

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
finalcluster = 'finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho';

%for h = 1:length(hemispheres(:,1))
for h = 1
    
    startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_' finalcluster]
    clusterdir = [startdir '/fcClusterImages'];
    metricdir = [startdir '/fcClusterMetric'];
    mkdir(metricdir);
    
    clusterimagename = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined/' finalcluster '.mat'];
    clusterimage = niigzopen(clusterimagename);
    
    m = max(clusterimage.img(:));
    
    for i = 1:m
        
        mat = load([clusterdir '/Cluster_' num2str(i) '.mat']);
        metric = ['Cluster' num2str(i)];
        matlab2metric_nonorm('/media/1TB/Pittsburgh_Competition/Subject1',metricdir,'L','white','Human.PC_Subject1',mat.netimagemat,metric);
 
    end
    
end
    
    
