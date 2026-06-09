function [ ] = interpolatedvoxel2nodemapping(dir,hemispheresSTRING,pdSTRING,subject,results,VoxelSize)
%Map Seed Voxels to Seed Nodes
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
    %VoxelSize = '2';
    FWHM = 5; %in mm
    DistanceFromSurface = 1; %in mm
    sigma = FWHM / (2 * (sqrt(2 * log(2))));
    ThreeDDistance = sigma * 3; %in mm
    if matlabpool('size') == 0  
        matlabpool open
    end
    for h = 1:length(hemispheres(:,1))
        for pd = 1:length(PD(:,1))
            hemisphere = hemispheres(h,:);
            PathDist = char(PD(pd,:));
            Seeds = niigzopen([dir '/ForFreeSurfer/ROIs/' hemisphere '_FreeSurferWhiteMatterSurface' VoxelSize '_ROI']);
            surface = gifti([dir '/ForFreeSurfer/PALS18K/Human.' subject '.' hemisphere '.white.18434.coord.gii']);
            surfacenormals = gifti([dir '/ForFreeSurfer/PALS18K/Human.' subject '.' hemisphere '.white.surfacenormals.18434.vector.gii']);
            metric = gifti([dir '/ForFreeSurfer/PALS18K/' hemisphere '.Gifti.gii']);
            %Coords = niigzopen([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/coords_for_fdt_matrix3']);
            Coords = load([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/coords_for_fdt_matrix3.txt']);
            %fdt_mat = niigzopen([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix' PathDist]);
            load([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix' PathDist '.mat']);
            if not(exist([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_Metrics' PathDist],'dir'))
                mkdir([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_Metrics' PathDist]);
            else
                unix(['rm -r ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_Metrics' PathDist]);
                mkdir([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_Metrics' PathDist]);
            end
            %I = Coords.img(:,1);
            %J = Coords.img(:,2);
            %K = Coords.img(:,3);
            I = Coords(:,1);
            J = Coords(:,2);
            K = Coords(:,3);
            %Seedsind = find(Seeds.img>0);
            %[I J K] = ind2sub(size(Seeds.img),Seedsind);
            voxels(:,1) = (I * Seeds.hdr.dime.pixdim(2)) + Seeds.hdr.hist.srow_x(4);
            voxels(:,2) = (J * Seeds.hdr.dime.pixdim(3)) + Seeds.hdr.hist.srow_y(4);
            voxels(:,3) = (K * Seeds.hdr.dime.pixdim(4)) + Seeds.hdr.hist.srow_z(4);
            nodes = surface.vertices;
            normals = surfacenormals.normals;
            averagesizes = zeros(length(nodes),1);
            fdt_node_matI = single(zeros(length(nodes),length(voxels)));
            pfnodes1 = nodes(:, 1);
            pfnodes2 = nodes(:, 2);
            pfnodes3 = nodes(:, 3);
            pfnormals1 = normals(:, 1);
            pfnormals2 = normals(:, 2);
            pfnormals3 = normals(:, 3);
            %parfor i = 1:length(nodes)
            for i = 1:length(nodes)
                %i
                displacement = zeros(length(voxels),3);
                displacement(:, 1) = voxels(:, 1) - pfnodes1(i);
                displacement(:, 2) = voxels(:, 2) - pfnodes2(i);
                displacement(:, 3) = voxels(:, 3) - pfnodes3(i);
                distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
                %{
                for j = 1:length(voxels)    
                    displacement(j,1) = voxels(j,1) - pfnodes1(i);
                    displacement(j,2) = voxels(j,2) - pfnodes2(i);
                    displacement(j,3) = voxels(j,3) - pfnodes3(i);
                    distance(j,1) = sqrt(displacement(j,1)^2 + displacement(j,2)^2 + displacement(j,3)^2);
                end
                %}
                CloseVoxInd = find(distance < ThreeDDistance);
                %distancefromsurface = zeros(length(CloseVoxInd),1);
                distancefromsurface = (displacement(CloseVoxInd,1) * pfnormals1(i)) + (displacement(CloseVoxInd,2) * pfnormals2(i)) + (displacement(CloseVoxInd,3) * pfnormals3(i));
                %for k = 1:length(CloseVoxInd)
                %    distancefromsurface(k,1) = (displacement(CloseVoxInd(k,1),1) * pfnormals1(i)) + (displacement(CloseVoxInd(k,1),2) * pfnormals2(i)) + (displacement(CloseVoxInd(k,1),3) * pfnormals3(i));
                %end
                InPlaneVoxInd = find(abs(distancefromsurface) < DistanceFromSurface);
                averagesizes(i,1) = length(InPlaneVoxInd);

                %{
                weights =  zeros(length(InPlaneVoxInd),1);
                distancevals =  zeros(length(InPlaneVoxInd),1);
                weightedrows = zeros(length(InPlaneVoxInd),length(voxels));
                rows = zeros(length(InPlaneVoxInd),length(voxels));
                %}

                distancevals = distance(CloseVoxInd(InPlaneVoxInd));%column vector
                weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                %rows = single(fdt_mat.img(CloseVoxInd(InPlaneVoxInd), :));
                rows = single(fdt_mat(CloseVoxInd(InPlaneVoxInd), :));
                weightedrows = (rows' * weights)'; %transposes not for columns
                %{
                for l = 1:length(InPlaneVoxInd)
                    distancevals(l,1) = distance(CloseVoxInd(InPlaneVoxInd(l)));
                    weights(l,1) = exp((-1 * distancevals(l,1)^2) / (2 * (sigma^2)));
                    rows(l,:) = fdt_mat.img(CloseVoxInd(InPlaneVoxInd(l)),:);
                    weightedrows(l,:) = rows(l,:) .* weights(l);
                end
                fdt_node_matI(i,:) = single(sum(weightedrows,1) / sum(weights));
                %}
                fdt_node_matI(i,:) = single(weightedrows / sum(weights));
            end
            clear fdt_mat
            fdt_node_mat = single(zeros(length(nodes),length(nodes)));
            pfnodes1 = nodes(:, 1);
            pfnodes2 = nodes(:, 2);
            pfnodes3 = nodes(:, 3);
            pfnormals1 = normals(:, 1);
            pfnormals2 = normals(:, 2);
            pfnormals3 = normals(:, 3);
            %parfor i = 1:length(nodes)
            for i = 1:length(nodes)
                %i
                displacement = zeros(length(voxels),3);
                displacement(:, 1) = voxels(:, 1) - pfnodes1(i);
                displacement(:, 2) = voxels(:, 2) - pfnodes2(i);
                displacement(:, 3) = voxels(:, 3) - pfnodes3(i);
                distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
                %{
                for j = 1:length(voxels)    
                    displacement(j,1) = voxels(j,1) - pfnodes1(i);
                    displacement(j,2) = voxels(j,2) - pfnodes2(i);
                    displacement(j,3) = voxels(j,3) - pfnodes3(i);
                    distance(j,1) = sqrt(displacement(j,1)^2 + displacement(j,2)^2 + displacement(j,3)^2);
                end
                %}
                CloseVoxInd = find(distance < ThreeDDistance);
                %distancefromsurface = zeros(length(CloseVoxInd),1);
                distancefromsurface = (displacement(CloseVoxInd,1) * pfnormals1(i)) + (displacement(CloseVoxInd,2) * pfnormals2(i)) + (displacement(CloseVoxInd,3) * pfnormals3(i));
                %for k = 1:length(CloseVoxInd)
                %    distancefromsurface(k,1) = (displacement(CloseVoxInd(k,1),1) * pfnormals1(i)) + (displacement(CloseVoxInd(k,1),2) * pfnormals2(i)) + (displacement(CloseVoxInd(k,1),3) * pfnormals3(i));
                %end
                InPlaneVoxInd = find(abs(distancefromsurface) < DistanceFromSurface);
                %{
                distancevals =  zeros(length(InPlaneVoxInd),1);
                weights =  zeros(length(InPlaneVoxInd),1);
                weightedcolumns = zeros(length(nodes),length(InPlaneVoxInd));
                columns = zeros(length(nodes),length(InPlaneVoxInd));
                for l = 1:length(InPlaneVoxInd)
                    distancevals(l,1) = distance(CloseVoxInd(InPlaneVoxInd(l)));
                    weights(l,1) = exp((-1 * distancevals(l,1)^2) / (2 * (sigma^2)));
                    columns(:,l) = fdt_node_matI(:,CloseVoxInd(InPlaneVoxInd(l)))
                    weightedcolumns(:,l) = columns(:,l) .* weights(l);
                end
                fdt_node_mat(:,i) = single(sum(weightedcolumns,2) / sum(weights));
                %}
                distancevals = distance(CloseVoxInd(InPlaneVoxInd));%column vector
                weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                columns = single(fdt_node_matI(:,CloseVoxInd(InPlaneVoxInd), :));
                weightedcolumns = (columns * weights); %transposes not for columns
                fdt_node_mat(:,i) = single(weightedcolumns / sum(weights));
            end
            %fdt_node_mat = single(fdt_node_mat * (single(eye(length(fdt_node_mat))) .* (single(repmat(single((mean(fdt_node_mat,2) .^-1)),1,length(fdt_node_mat)))))); %Normalize by simple division of connection density
            %meanrows = mean(fdt_node_mat,2);
            %fdt_node_mat = single(fdt_node_mat ./ single(repmat(meanrows,1,length(fdt_node_mat))));
            %meanrows = mean(fdt_node_mat,1);%reuse: this is mean columns, but we don't want another variable eating memory
            %fdt_node_mat = single(fdt_node_mat ./ single(repmat(meanrows,length(fdt_node_mat), 1)));
            %meanrows = mean(fdt_node_mat,2);
            %fdt_node_mat = single(fdt_node_mat ./ meanrows(:, ones(size(fdt_node_mat,2),1)));
            clear fdt_node_matI
            fdt_node_mat = single((fdt_node_mat + fdt_node_mat')/2); %Explicitly Resymmetrize to correct for rounding errors
            metric.cdata = mean(fdt_node_mat,2);
            giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_meanmatrix' PathDist '0_OriginalMean_18434'],['0_OriginalMean_meanmatrix' PathDist]);
            fdt_node_mat_mean = mean(mean(fdt_node_mat));
            myones = single(ones(size(fdt_node_mat, 1), 1));
            for i = 1:10
                %i
                meanrows = single(sqrt(mean(fdt_node_mat, 2)));
                meancols = meanrows';
                fdt_node_mat = fdt_node_mat ./ meanrows(:, myones);
                fdt_node_mat = fdt_node_mat ./ meancols(myones, :);%don't need to transpose myones, indexing arrays are always used flat
            end
            
            fdt_node_mat = fdt_node_mat * fdt_node_mat_mean;
            fdt_node_mat = round(fdt_node_mat);
            
            metric.cdata = mean(fdt_node_mat,1)';
            giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_meanmatrix' PathDist 'acrosscolumns_18434'],['0_acrosscolumns_meanmatrix' PathDist]);
            metric.cdata = mean(fdt_node_mat,2);
            giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_meanmatrix' PathDist 'acrossrows_18434'],['0_acrossrows_meanmatrix' PathDist]);
            %fdt_node_mat = fdt_node_mat'; %Calculate the Gradients Across the other dimension
            parfor i = 1:length(nodes)
                %i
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
                pfmetric = metric;
                pfmetric.cdata = fdt_node_mat(i,:)';
                giftimetricsave(pfmetric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/0_Metrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434'],[num2str(ZEROES) num2str(i)]);
                %save(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/Metrics' PathDist '/' num2str(ZEROES)  num2str(i) '.gii'],'GZipBase64Binary');
                %unix(['mv ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/Metrics' PathDist '/'  num2str(ZEROES)  num2str(i) '.gii ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/Metrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434.metric']);
                %unix(['caret_command -metric-set-column-name ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/Metrics' PathDist '/' num2str(ZEROES) num2str(i) '_18434.metric 1 ' num2str(ZEROES) num2str(i)]); 
            end
            fdt_node_matname = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix' PathDist '_nodes_0'];
            %metric.cdata = mean(fdt_node_mat,1)';
            %giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/meanmatrix' PathDist 'acrosscolumns_18434'],['meanmatrix' PathDist]);
            %metric.cdata = mean(fdt_node_mat,2);
            %giftimetricsave(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/meanmatrix' PathDist 'acrossrows_18434'],['meanmatrix' PathDist]);

            %save(metric,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/meanmatrix' PathDist '.gii'],'GZipBase64Binary');
            %unix(['mv ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/meanmatrix' PathDist '.gii ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/meanmatrix' PathDist '_18434.metric']);
            %unix(['caret_command -metric-set-column-name ' dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/meanmatrix' PathDist '_18434.metric 1 meanmatrix' PathDist]); 
            %fdt_node_mat = gifti(fdt_node_mat);
            save(fdt_node_matname,'fdt_node_mat','-v7.3');
            %save(fdt_node_mat,fdt_node_matname,'GZipBase64Binary');
            clear fdt_node_mat 
        end
    end
    matlabpool close
end

%Snipit for generating kernel files for a given node in debug mode%newimage.img = zeros(size(Seeds.img));
%for u = 1:length(InPlaneVoxInd)
%newimage.img((Coords.img((CloseVoxInd(InPlaneVoxInd(u))),1)+1),(Coords.img((CloseVoxInd(InPlaneVoxInd(u))),2)+1),(Coords.img((CloseVoxInd(InPlaneVoxInd(u))),3)+1)) = weights(u);
%end
%niigzsave(newimage,'newimage');
