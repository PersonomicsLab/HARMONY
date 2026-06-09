function [net_matrix_indirect] = indirect_connector_network_alt(numsteps)
%Add inirect connections to direct connections between voxels
    global indirectrow
    global net_matrix
    global rowweights
    hemispheres = ['L';'R'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    %for h = 1:length(hemispheres(:,1))
    for h = 1
        
        %Read in fdt matrix
        startdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho'];
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_finalcluster_kmeans_init143_2.55_fcMRI_fDTI_iDTI_avg_wt2.63_matrix2_rho'];

        net_mat = load([startdir '/Network_matrix_diff']);
        
        net_matrix = net_mat.networkmat;
        
        
        disp('done loading')
        
        %Add indirect connections to direct connections with weighting
        rowweights = zeros(size(net_matrix));
        for i = 1:length(net_matrix(:,1))
            
            maxdrow = max(net_matrix(i,:));
            rowweights(i,:) = net_matrix(i,:)/maxdrow;
        
        end
        
        net_matrix_indirect = zeros(size(net_matrix));    
        for i = 1:length(net_matrix(:,1))
            i
            indirectrow = zeros(1,length(net_matrix(1,:)));
            p = numsteps;
            
            
            indirectrow = indirect_calc(rowweights(i,:),p,net_matrix,rowweights,indirectrow);
          
            indirectrow = indirectrow - double(rowweights(i,i))*double(net_matrix(i,:));
            
            net_matrix_indirect(i,:) = double(net_matrix(i,:)) + indirectrow;    
        
        end
        
        %Save final matrix including indirect connections
        netindirectmatname = [resultdir '/Network_matrix_diff_indirect_alt_3'];
        save(netindirectmatname,'net_matrix_indirect');
       
    end
end
%------------------------------------------------------------------
function [indirectrow] = indirect_calc(rowweight,p,net_matrix,rowweights,indirectrow)

            ind = find(rowweight>0);
            for j = 1:length(ind)
  
                if p==1
                    indirectrow = double(rowweight(ind(j)))*double(net_matrix(ind(j),:))+indirectrow;
                else
                    indirectrow = indirect_calc(rowweight(j)*rowweights(ind(j),:),p-1,net_matrix,rowweights,indirectrow);
                end 
                
            end
end