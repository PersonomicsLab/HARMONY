function [fdt_node_mat_indirect] = indirect_connector_matrix3_nodes(dir,hemispheresSTRING,pdSTRING,results,indirectiteration)
%Add inirect connections to direct connections between voxels
    indirectiterationminusone=indirectiteration-1;
    %numsteps=1;
    minweight=0;
    
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    switch pdSTRING
        case '3 3_pd'
            PD = {'3';'3_pd'};
        case '3'
            PD = {'3'};
        case '3_pd'
            PD = {'3_pd'};
    end
    
    if matlabpool('size') == 0  
        matlabpool open
    end
    for h = 1:length(hemispheres(:,1))
        for pd = 1:length(PD(:,1))
            hemisphere = hemispheres(h,:);
            PathDist = char(PD(pd,:));
        
            %Read in fdt matrix
            resultdir = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results'];

            load([resultdir '/fdt_matrix' PathDist '_nodes_' num2str(indirectiterationminusone)]);
            fdt_node_mat = single(fdt_node_mat);
            if not(exist([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_Metrics' PathDist],'dir'))
                mkdir([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_Metrics' PathDist]);
            else
                unix(['rm -r ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_Metrics' PathDist]);
                mkdir([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_Metrics' PathDist]);
            end

            %disp('done loading')


            %Add indirect connections to direct connections with weighting
            %Vectorize
            %{
            rowweights = zeros(size(fdt_node_mat));
            for i = 1:length(fdt_node_mat(:,1))

                maxdrow = max(fdt_node_mat(i,:));
                rowweights(i,:) = fdt_node_mat(i,:)/maxdrow;

            end
            %}
            myones = single(ones(size(fdt_node_mat,1),1));
            sumdrow = sum(fdt_node_mat,2);
            rowweights = single(fdt_node_mat ./ sumdrow(:,myones));
            
            fdt_node_mat_indirect = single(zeros(size(fdt_node_mat)));
            %indirectrow = zeros(1,length(fdt_node_mat(1,:)));
            %for i = 1:size(fdt_node_mat,1)
            %%{
            parfor (i = 1:size(fdt_node_mat,1), 4)
                i
                %pfindirectrow = indirectrow;
                %pfindirectrow = zeros(1, size(fdt_node_mat, 2));
                %p = numsteps;

                rowweight = rowweights(i,:);
                mask = rowweight>minweight;
                rowweight = rowweight';
                pfindirectrow = sum(fdt_node_mat(mask, :) .* rowweight(mask, ones(size(fdt_node_mat,1),1)), 1); 

                %pfindirectrow = indirect_calc(rowweight,p,fdt_node_mat,rowweights,minweight);

                %wtf is this for?
                %pfindirectrow = pfindirectrow - single(rowweights(i,i))*single(fdt_node_mat(i,:)); %Need to slice rowweights

                %fdt_node_mat_indirect(i,:) = single(fdt_node_mat(i,:)) + pfindirectrow;    
                fdt_node_mat_indirect(i,:) = single(round(pfindirectrow));
                
                if i <= 9
                        ZEROES = '0000';
                elseif i >= 10 && i <= 99
                        ZEROES = '000';
                elseif i >= 100 && i <= 999
                        ZEROES = '00';
                elseif i >= 1000 && i <= 9999
                        ZEROES = '0';
                elseif i >= 10000
                        ZEROES = '';
                end
                %pfmetric = metric;
                %pfmetric.cdata = fdt_node_mat(i,:)';
                giftimetric = gifti(fdt_node_mat_indirect(i,:)');
                giftimetricsave(giftimetric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_Metrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434'],[num2str(ZEROES) num2str(i)]);

                
            end
            %%}
            metric = gifti(mean(fdt_node_mat_indirect,1)');
            giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_meanmatrix' PathDist 'acrosscolumns_18434'],[ num2str(indirectiteration) '_acrosscolumns_meanmatrix' PathDist]);
            metric = gifti(mean(fdt_node_mat_indirect,2));
            giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(indirectiteration) '_meanmatrix' PathDist 'acrossrows_18434'],[ num2str(indirectiteration) '_acrossrows_meanmatrix' PathDist]);

            %Save final matrix including indirect connections
            fdtindirectmatname = [resultdir '/fdt_matrix' PathDist '_nodes_' num2str(indirectiteration)];
            fdt_node_mat = fdt_node_mat_indirect;
            save(fdtindirectmatname,'fdt_node_mat','-v7.3');
            clear fdt_node_mat fdt_node_mat_indirect rowweights
        end
       
    end
    matlabpool close

end
%------------------------------------------------------------------
%function [pfindirectrow] = indirect_calc(rowweight,p,fdt_matrix,rowweights,minweight)
            %vectorize with logical indexing
            %this should either work or fail due to dimension mismatch, i
            %think
            %mask = rowweight>minweight;
            
            %pfindirectrow = sum(rowweight(mask, ones(size(fdt_matrix,2))) .* fdt_matrix(mask, :), 1); 
            %rowweight = rowweight';
            %pfindirectrow = sum(fdt_matrix(mask, :) .* rowweight(mask, ones(size(fdt_matrix,1),1)), 1); 
            %if p > 1
            %    pfindirectrow = indirect_calc(pfindirectrow, p - 1, fdt_matrix, rowweights,minweight);%recurse if multiple depths
            %end
            %pfindirectrow = pfindirectrow + rowweight';%add our initial weight and return it
            %{
            ind = find(rowweight>0);
            for j = 1:length(ind)
                
                if p==1
                    pfindirectrow = single(rowweight(ind(j)))*single(fdt_matrix(ind(j),:))+pfindirectrow;
                else
                    pfindirectrow = indirect_calc(rowweight(j)*rowweights(ind(j),:),p-1,fdt_matrix,rowweights,pfindirectrow);
                end 
                
            end
            %}
            %myones = single(ones(size(fdt_matrix,1),1));
            %rowweightInd = rowweight > 0;
            %if p==1
            %    pfindirectrow = (fdt_matrix(rowweightInd,:) .* rowweight(rowweight(rowweightInd)',myones)) + pfindirectrow;
            %else
            %    for j = 1:length(rowweightInd)
            %        pfindirectrow = indirect_calc(rowweight(j) * rowweights(rowweightInd,:),p-1,fdt_matrix,rowweights,pfindirectrow);
            %    end
            %end
%end
