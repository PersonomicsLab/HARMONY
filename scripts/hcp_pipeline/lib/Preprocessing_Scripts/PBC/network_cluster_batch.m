function [networkmat] = network_cluster_batch(dir,hemispheresSTRING,results,subject,kmeansfile)
%Build network representing the strength of connectivity of
%each cluster to every other cluster

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    distancecorrect = {'' '_pd'};    
    
    for h = 1:length(hemispheres(:,1))
        h
        for d = 1:length(distancecorrect(1,:))
            d
            startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_' kmeansfile '/'];
            clusterimagename = [dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) '_' kmeansfile];
            clusterimagemat = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/' kmeansfile '.mat']);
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
                clustdir = [startdir num2str(j) '_Results' char(distancecorrect(1,d)) '/1/'];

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
            networkmatname = [startdir '/Network_Matrix_Diffusion' char(distancecorrect(1,d))];
            save(networkmatname,'networkmat');


            %Create images showing each clusters target connectivity
            clusterdir = [startdir 'ClusterImages' char(distancecorrect(1,d))];
            metricdir = [startdir 'ClusterMetrics' char(distancecorrect(1,d))];
            mkdir(clusterdir);
            mkdir(metricdir);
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
                matlab2metric_nonorm(dir,metricdir,hemispheres(h,:),'white',['Human.' subject],netimagemat,['Cluster_' num2str(t)])
                %unix(['caret_command -volume-map-to-surface ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.white.Fiducial.coord ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.sphere.73730.topo ' metricdir '/Cluster' num2str(t) '.metric ' metricdir '/Cluster' num2str(t) '.metric METRIC_AVERAGE_NODES ' clusterdir '/Cluster' num2str(t) '.nii.gz']);
            end
        end
    end
end

        
        