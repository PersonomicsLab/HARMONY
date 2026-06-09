function [networkmat] = network_cluster_fMRI(varargin)

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';

%for h = 1:length(hemispheres(:,1))
for h = 1    
    
    node_atlas = load([dir '/NodeAtlas/subject_p00_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_node_atlas_trunc']);
    startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho/'];
    clusterimagename = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_fDTI_iDTI_Combined/finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho.mat'];
    clusterimagemat = load(clusterimagename);
    clusterimage = niigzopen(clusterimagename);
    
    m = max(clusterimage.img(:));
    
    %Build matrix of timecourses
    timecoursemat = zeros(length(clusterimagemat.finalclusters(:,1)),length(clusterimagemat.finalclusters(1,:)),298);
    for i = 1:length(node_atlas.node_atlas(:,1))
        
        timecourse = load([dir '/Timecourses/vcp00_' num2str(node_atlas.node_atlas(i,6)) '_' num2str(node_atlas.node_atlas(i,7)) '_' num2str(node_atlas.node_atlas(i,8)) '_tcurve.txt']);
        timecoursemat(node_atlas.node_atlas(i,2),node_atlas.node_atlas(i,1),:) = timecourse;
    
    end
    
    
    %Calculate size of each seed cluster and their subscripts
    for j = 1:m
        
        [subsmat.(['subx' num2str(j)]) subsmat.(['suby' num2str(j)])] = ind2sub(size(clusterimagemat.finalclusters),find(clusterimagemat.finalclusters(:)==j));
        inds.(['ind' num2str(j)]) = find(clusterimage.img(:)==j);
        indsmat.(['ind' num2str(j)]) = find(clusterimagemat.finalclusters(:)==j);
        sizeclusters(j) = length(find(clusterimage.img(:)==j));
   
    end
    
    %Calculate average time course for each cluster
    avgtimecourse = zeros(m,length(timecoursemat(1,1,:)));
    for p = 1:m
        p
        addtimecourse = zeros(1,length(timecoursemat(1,1,:)));
        for s = 1:sizeclusters(p)
            
            addtimecourse = addtimecourse + reshape(timecoursemat(subsmat.(['subx' num2str(p)])(s),subsmat.(['suby' num2str(p)])(s),:),1,length(timecoursemat(1,1,:)));
            
        end
        avgtimecourse(p,:) = addtimecourse/sizeclusters(p);
        
    end
    
    %Calculate correlation between average timecourses of all clusters
    networkmat = corrcoef(avgtimecourse');
    networkmatname = [startdir '/Network_matrix_fcMRI'];
    save(networkmatname,'networkmat');
    
    %Create images showing each clusters target connectivity
    clusterdir = [startdir 'fcClusterImages'];
    mkdir(clusterdir);
    for t = 1:m
        t
        netimage = clusterimage;
        netimage.img = zeros(size(netimage.img));
        netimagemat = zeros(size(clusterimagemat.finalclusters));
        
        for p = 1:m
            
            if t==p
                netimage.img(inds.(['ind' num2str(p)])(:)) = 0;
                netimagemat(indsmat.(['ind' num2str(p)])(:)) = 0;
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
    