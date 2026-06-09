function [fdt_matrix_indirect] = indirect_connector_network(varargin)
%Add inirect connections to direct connections between voxels
    
    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    %for h = 1:length(hemispheres(:,1))
    for h = 1
        
        %Read in fdt matrix
        startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho'];
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho'];

        net_mat = load([startdir '/Network_matrix_diff']);
        
        net_matrix = net_mat.networkmat;
        net_matrix_indirect = zeros(size(net_matrix));
        
        disp('done loading')
        
        %Add indirect connections to direct connections with weighting
        for i = 1:length(net_matrix(:,1))
            i
                
            directrow = double(net_matrix(i,:));
            maxdrow = max(directrow);
            indirectrow = zeros(1,length(directrow));
            tic;
            rowweight = directrow/maxdrow;
            ind = find(rowweight>0);
            for j = 1:length(ind)
            %for j = 1:length(directrow(1,:))
                
                indirectrow = double(rowweight(ind(j)))*double(net_matrix(ind(j),:))+indirectrow;
                %indirectrow = double(rowweight(j))*double(fdt_matrix.img(j,:))+indirectrow;
                
            end
            toc;
            indirectrow = indirectrow - double(rowweight(i))*double(net_matrix(i,:));
            
            net_matrix_indirect(i,:) = double(net_matrix(i,:)) + indirectrow;
            clear ind        
        
        end
        
        %Save final matrix including indirect connections
        netindirectmatname = [resultdir '/Network_matrix_diff_indirect'];
        save(netindirectmatname,'net_matrix_indirect');
       
    end

end
