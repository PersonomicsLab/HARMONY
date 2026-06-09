function [numclusters] = Cluster_fdt_summer_new_batch(dir,hemispheresSTRING,subject,resultsfcMRI,resultsDTI,resultscombined,kmeansfile)

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end

    matricies = ['f';'i'];

    directindirect = {'direct' 'indirect'};    
    

    for h = 1:length(hemispheres(:,1))
        h
        for di = 1:length(directindirect(1,:))
            di
            for m = 1:length(matricies(:,1))
                m
                startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultsDTI];
                fdt_matrix = load([startdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di)) '_3mmROIs_allcol.mat']);
                coords = load([startdir '/IJKfromXYZ_3mm' matricies(m,:) '_' char(directindirect(1,di)) '.mat']);
                fdt_coords = coords.IJK(:,1:3);
                tract_coords = niigzopen([startdir '/tract_space_coords_for_fdt_matrix2']);
                ParcellationFile = niigzopen([dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultscombined '/finalcluster_' kmeansfile]);
                clusters = ParcellationFile.img;
                clusterdir = [startdir '/ClusterImages_Sum_' matricies(m,:) '_' char(directindirect(1,di))];
                metricdir = [startdir '/ClusterImages_Sum_Metrics_'  matricies(m,:) '_' char(directindirect(1,di))];
                mkdir(clusterdir)
                mkdir(metricdir)
                
                numclusters = max(max(max(clusters)));
                
                %For each cluster find the sum of path distribution and create an
                %image representing it
                for i=9:numclusters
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
                    sumcluster = zeros(1,length(fdt_matrix.ROI_matrix(1,:)));
                    for m=1:length(ind)
                        sumcluster = sumcluster + double(fdt_matrix.ROI_matrix(ind(m),:));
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
                    
                    sumname = [clusterdir '/Cluster_' num2str(i)];
                    niigzsave(image, sumname);
                    unix(['caret_command -volume-map-to-surface ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.white.Fiducial.coord ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.sphere.73730.topo ' metricdir '/Cluster' num2str(i) '.metric ' metricdir '/Cluster' num2str(i) '.metric METRIC_AVERAGE_NODES ' clusterdir '/Cluster' num2str(i) '.nii.gz']);
                    
                    clear ind
                    clear sumcluster
                    clear sumname
                    clear X Y Z Xtract Ytract Ztract
                    clear sumimage suming
                    clear cluster cluster_coords
                end
            end
        end
        
        
        startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultsfcMRI];
        fdt_matrix = load([startdir '/fcMRI_matrix2.mat']);
        coords = load([startdir '/Midthickness_IJKfromXYZ_3mm.mat']);
        fdt_coords = coords.IJK(:,1:3);
        fcMRI_Mask = niigzopen([dir '/FromAlex/glm_atlas_mask_333_3']);
        ParcellationFile = niigzopen([dir '/ForFreeSurfer/Results/' hemispheres(h,:) resultscombined '/finalcluster_midthickness_' kmeansfile]);
        clusters = ParcellationFile.img;
        clusterdir = [startdir '/ClusterImages_Sum_fcMRI'];
        metricdir = [startdir '/ClusterImages_Sum_Metrics_fcMRI'];
        mkdir(clusterdir)
        mkdir(metricdir)
        
        numclusters = max(max(max(clusters)));
        
        %For each cluster find the sum of path distribution and create an
        %image representing it
        for i=9:numclusters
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
            sumcluster = zeros(1,length(fdt_matrix.fcMRIs_mat(1,:)));
            for m=1:length(ind)
                sumcluster = sumcluster + double(fdt_matrix.fcMRIs_mat(ind(m),:));
            end
            
            
            %Create image of summed path distributions
            image = ParcellationFile;
            image.img = zeros(size(image.img));
            mask = fcMRI_Mask.img;
            maskind = find(mask==1);
            [Xmask Ymask Zmask] = ind2sub(size(mask),maskind);

            Xtract = Xmask;
            Ytract = Ymask;
            Ztract = Zmask;
            
            for n=1:length(Xtract)
                image.img(Xtract(n)+1,Ytract(n)+1,Ztract(n)+1) = sumcluster(n);
            end
            
            sumname = [clusterdir '/Cluster_' num2str(i)];
            niigzsave(image, sumname);
            unix(['caret_command -volume-map-to-surface ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.midthickness.Fiducial.coord ' dir '/ForFreeSurfer/Human.' subject '.' hemispheres(h,:) '.sphere.73730.topo ' metricdir '/Cluster' num2str(i) '.metric ' metricdir '/Cluster' num2str(i) '.metric METRIC_AVERAGE_NODES ' clusterdir '/Cluster' num2str(i) '.nii.gz']);
            
            clear ind
            clear sumcluster
            clear sumname
            clear X Y Z Xtract Ytract Ztract
            clear sumimage suming
            clear cluster cluster_coords
        end
    end
end
