function [networkmat] = network_cluster_fMRI_new(dir,hemispheresSTRING,results,subject,InputName,clusterimage)
%Build network representing functional connectivity of
%each cluster to every other cluster

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    timevol = niigzopen([dir '/FromAlex/' InputName '_3']);
    
for h = 1:length(hemispheres(:,1))
    
    clusterimagename = [dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) '_finalcluster_midthickness_' clusterimage];
    startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_' clusterimage];
    clusterimagemat = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/finalcluster_midthickness_' clusterimage '.mat']);
    clusterimage = niigzopen(clusterimagename);
    
    m = max(clusterimage.img(:));

    %Calculate average time course for each cluster
    avgtimecourse = zeros(m,length(timevol.img(1,1,1,:)));
    for p = 1:m
        p
        %Identify cluster coordinates from parcellation
        cluster = find(clusterimage.img==p);
        [X,Y,Z] = ind2sub(size(clusterimage.img),cluster);
        sizecluster = length(find(clusterimage.img(:)==p));
        
        %Calculate average time course
        addtimecourse = zeros(1,length(timevol.img(1,1,1,:)));
        for s = 1:sizecluster
            
            addtimecourse = addtimecourse + reshape(timevol.img(X(s),Y(s),Z(s),:),1,length(timevol.img(1,1,1,:)));
            
        end
        avgtimecourse(p,:) = addtimecourse/sizecluster;
        
    end
    
    %Calculate correlation between average timecourses of all clusters
    networkmat = corrcoef(avgtimecourse');
    networkmatname = [startdir '/Network_Matrix_fcMRI'];
    save(networkmatname,'networkmat');
    
    %Create images showing each clusters target connectivity
    clusterdir = [startdir '/fcClusterImages'];
    metricdir = [startdir '/fcClusterMetrics'];
    mkdir(clusterdir);
    mkdir(metricdir);
    for j = 1:m
       
        inds.(['ind' num2str(j)]) = find(clusterimage.img(:)==j);
        indsmat.(['ind' num2str(j)]) = find(clusterimagemat.finalclusters(:)==j);
     
    end
    
    
    
    for t = 1:m
        t
        netimage = clusterimage;
        netimage.img = zeros(size(netimage.img));
        netimagemat = zeros(size(clusterimagemat.finalclusters));
        
        for p = 1:m
            
            if t==p
                netimage.img(inds.(['ind' num2str(p)])(:)) = -1;
                netimagemat(indsmat.(['ind' num2str(p)])(:)) = -1;
            else
                netimage.img(inds.(['ind' num2str(p)])(:)) = networkmat(t,p);
                netimagemat(indsmat.(['ind' num2str(p)])(:)) = networkmat(t,p);
            end
        end
        
        netimagename = [clusterdir '/Cluster_' num2str(t)];
        niigzsave(netimage,netimagename);
        save(netimagename,'netimagemat');
        matlab2metric_nonorm(dir,metricdir,hemispheres(h,:),'midthickness',['Human.' subject],netimagemat,['Cluster_' num2str(t)])
        %unix(['caret_command -volume-map-to-surface ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.white.Fiducial.coord ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.sphere.73730.topo ' metricdir '/Cluster' num2str(t) '.metric ' metricdir '/Cluster' num2str(t) '.metric METRIC_AVERAGE_NODES ' clusterdir '/Cluster' num2str(t) '.nii.gz']);
    end
    
 end
    