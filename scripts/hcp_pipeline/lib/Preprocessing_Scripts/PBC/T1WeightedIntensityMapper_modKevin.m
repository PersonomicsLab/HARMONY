function [ ] = T1WeightedIntensityMapper_modKevin(dir,ForFreeSurfer,hemispheresSTRING,subject,valuesFile,FWHM,depth,factor)

    if matlabpool('size') == 0  
        matlabpool open local
    end

    

%Map T1-weighted intensities to the midthickness surface

%FWHM = 10; %in mm
sigma = FWHM / (2 * (sqrt(2 * log(2))));
%ThreeDDistance = sigma * 3; %in mm

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end

for h = 1:length(hemispheres(:,1))
    hemisphere = hemispheres(h,:);
    
    grey = niigzopenforceneuro([dir '/T1/' hemisphere '_FSGrey']);
    %white = niigzopenforceneuro('FSWhite');
    midthickness = gifti([dir '/T1/' subject '.' hemisphere '.midthickness.native.coord.gii']);
    grey = grey.img;
    %white = white.img;
    midthickness = midthickness.vertices;
    Volume = niigzopenforceneuro([dir '/T1/' valuesFile]);
    %whitesurface = gifti('Glasser_Pilot.L.white.native.coord.gii');
    %whitesurface = whitesurface.vertices;

    greynormals = gifti([dir '/T1/' subject '.' hemisphere '.midthickness.native.vector.gii']);
    %whitenormals = gifti('Glasser_Pilot.L.white.native.vector.gii');
    greynormals = greynormals.normals;
    %whitenormals = whitenormals.normals;

    thickness = gifti([dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.thickness.native.metric']);
    thickness = thickness.cdata;
    
    curvature = gifti([dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.curvature.native.metric']);
    curvature = curvature.cdata;
    
    r = corrcoef(curvature,thickness)
    p = polyfit(curvature,thickness,1)
    
    unix(['echo ' num2str(r(1,2)) ' ' num2str(p(1,1)) ' > ' dir '/' ForFreeSurfer '/Native/left.txt']);
    
    corrthickness = thickness - (curvature * p(1,1));
    giftimetricsave(corrthickness',[dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.corrthickness.native'],[ subject '.' hemisphere '.corrthickness'])
    
    %corrthickness = thickness; %Don't think its worth rerunning everything because corrthickness made almost no change to the maps

    greyInd = find(grey == 1);
    greyLInd = grey == 1;
    [I J K] = ind2sub(size(grey),greyInd);

    X = (I-1 * Volume.hdr.dime.pixdim(2)) + Volume.hdr.hist.srow_x(4);
    Y = (J-1 * Volume.hdr.dime.pixdim(3)) + Volume.hdr.hist.srow_y(4);
    Z = (K-1 * Volume.hdr.dime.pixdim(4)) + Volume.hdr.hist.srow_z(4);

    greyCoords = [X Y Z];

    %whiteInd = find(white == 1);
    %whiteLInd = white == 1;
    %[I J K] = ind2sub(size(white),whiteInd);

    %X = (I-1 * Volume.hdr.dime.pixdim(2)) + Volume.hdr.hist.srow_x(4);
    %Y = (J-1 * Volume.hdr.dime.pixdim(3)) + Volume.hdr.hist.srow_y(4);
    %Z = (K-1 * Volume.hdr.dime.pixdim(4)) + Volume.hdr.hist.srow_z(4);

    %whiteCoords = [X Y Z];

    values = Volume.img(greyLInd);
    meanvalues = mean(values);
    stdvalues = std(values);
    upperlimit = meanvalues + stdvalues;
    lowerlimit = meanvalues - stdvalues;
    neighbors = textread([dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.neighbors_d' num2str(depth) '.native.txt'],'%s','delimiter','\n','bufsize',65536);
    metricgrey = zeros(length(midthickness),1);
    parfor i = 1:length(midthickness)
        %i
        %tic
        if thickness(i) ~= 0
            displacement = zeros(length(greyCoords),3);
            displacement(:, 1) = greyCoords(:, 1) - midthickness(i,1);
            displacement(:, 2) = greyCoords(:, 2) - midthickness(i,2);
            displacement(:, 3) = greyCoords(:, 3) - midthickness(i,3);
            distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
            CloseVoxInd = find(distance < thickness(i));
            distancefromsurface = (displacement(CloseVoxInd,1) * greynormals(i,1)) + (displacement(CloseVoxInd,2) * greynormals(i,2)) + (displacement(CloseVoxInd,3) * greynormals(i,3));
            DistanceFromSurface = thickness(i)/2;
            InPlaneVoxInd = find(abs(distancefromsurface) < DistanceFromSurface);
            if ~isempty(InPlaneVoxInd)
                vals = single(values(CloseVoxInd(InPlaneVoxInd)));
                NoBloodVoxInd = vals < upperlimit;
                NoCSFVoxInd = vals > lowerlimit;
                GoodVoxInd = NoBloodVoxInd & NoCSFVoxInd;
                if ~isempty(InPlaneVoxInd(GoodVoxInd))
                    distancevals = distance(CloseVoxInd(InPlaneVoxInd(GoodVoxInd)));
                    newvals = vals(GoodVoxInd);
                    weights = exp(-distancevals .^ 2 / (2 * (sigma) ^ 2));
                    weightedvals = (newvals' * weights)';
                    metricgrey(i) = single(weightedvals / sum(weights));
                end
            end
            %toc
        end
    end

    giftimetricsave(metricgrey',[dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.T1DividedByT2.native'],[ subject '.' hemisphere '.T1DividedByT2']);
    unix(['caret_command -metric-smoothing ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.midthickness.native.coord.gii ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.native.topo.gii ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.T1DividedByT2.native.metric ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.T1DividedByT2_s' num2str(FWHM) '.native.metric GEOGAUSS 1 1 -geo-gauss ' num2str(sigma)]);

    metricgreyro = metricgrey;
    parfor i = 1:length(midthickness)
        %i
        %tic
        if thickness(i) ~= 0
%             nodeneighbors = str2num(neighbors{i})'+1;
%             thicknessneighbors = corrthickness(nodeneighbors);
%             myelinneighbours = metricgrey(nodeneighbors);
%             meanthickness = mean(thicknessneighbors);
%             stdthickness = std(thicknessneighbors);
%             meanvalue = mean(valueneighbors);
%             stdvalue = std(valueneighbors);
%             NotTooSmall = thicknessneighbors > (meanthickness - (factor * stdthickness));
%             NotTooBig = thicknessneighbors < (meanthickness + (factor * stdthickness));
%             NotTooSmallMyelin = myelinneighbours > (meanvalue - (factor * stdvalue));
%             NotTooBigMyelin = myelinneighbours < (meanvalue + (factor * stdvalue));
%             NotZeroMyelin = myelinneighbours ~= 0;
%             GoodNodeInd = NotTooSmall & NotTooBig & NotTooSmallMyelin & NotTooBigMyelin & NotZeroMyelin;
%             valueneighbors = metricgrey(nodeneighbors(GoodNodeInd));
            
            
            nodeneighbors = str2num(neighbors{i})'+1;
            thicknessneighbors = corrthickness(nodeneighbors);
            myelinneighbours = metricgrey(nodeneighbors);
            meanthickness = mean(thicknessneighbors);
            stdthickness = std(thicknessneighbors);
            meanmyelin = mean(myelinneighbours);
            stdmyelin = std(myelinneighbours);
            NotTooSmall = thicknessneighbors > (meanthickness - (factor * stdthickness));
            NotTooBig = thicknessneighbors < (meanthickness + (factor * stdthickness));
            NotTooSmallMyelin = myelinneighbours > (meanmyelin - (factor * stdmyelin));
            NotTooBigMyelin = myelinneighbours < (meanmyelin + (factor * stdmyelin));
            NotZeroMyelin = myelinneighbours ~= 0;
            GoodNodeInd = NotTooSmall & NotTooBig & NotTooSmallMyelin & NotTooBigMyelin & NotZeroMyelin;
            valueneighbors = metricgrey(nodeneighbors(GoodNodeInd));
            meanvalue = mean(valueneighbors);
            stdvalue = std(valueneighbors);
            
            if ((corrthickness(i) < meanthickness - (factor * stdthickness) || corrthickness(i) > meanthickness + (factor * stdthickness)) && (metricgrey(i) < meanvalue - (factor * stdvalue) || metricgrey(i) > meanvalue + (factor * stdvalue))) || metricgrey(i) == 0
                i
                disp(['corrthickness=' num2str(corrthickness(i)) ' meanthickness=' num2str(meanthickness) ' stdthickness=' num2str(stdthickness)])
                disp(['value=' num2str(metricgrey(i)) ' meanvalue=' num2str(meanvalue) ' stdvalue=' num2str(stdvalue)])
                random = rand(1)*10000;
                success = 0;
                while success == 0
                    success = 1;
                    try
                        unix(['caret_command -surface-geodesic ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.midthickness.native.coord.gii ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.native.topo.gii ' dir '/' ForFreeSurfer '/Native/temp' num2str(random) '.metric true -node ' num2str(i-1)]);
                        geodesicnode = gifti([dir '/' ForFreeSurfer '/Native/temp' num2str(random) '.metric']);
                        geodesicnode = geodesicnode.cdata;
                        unix(['rm ' dir '/' ForFreeSurfer '/Native/temp' num2str(random) '.metric']);
                    catch
                        success = 0;
                        disp('failure, retrying')
                    end
                end
                distancevals = geodesicnode(nodeneighbors(GoodNodeInd));
                weights = exp(-distancevals .^ 2 / (2 * (sigma) ^ 2));
                vals = single(metricgrey(nodeneighbors(GoodNodeInd)));
                weightedvals = (vals' * weights)';
                metricgreyro(i) = single(weightedvals / sum(weights));
                % change NaN to 0 (they are on the central medial area)
                if isnan(metricgreyro(i))
                    metricgreyro(i) = 0;
                end
            end
            %toc
        end
    end
    giftimetricsave(metricgreyro',[dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.T1DividedByT2_RemovedOutliers.native'],[subject '.' hemisphere '.T1DividedByT2_RemovedOutliers']);
    unix(['caret_command -metric-smoothing ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.midthickness.native.coord.gii ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.native.topo.gii ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.T1DividedByT2_RemovedOutliers.native.metric ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.T1DividedByT2_RemovedOutliers_s' num2str(FWHM) '.native.metric GEOGAUSS 1 1 -geo-gauss ' num2str(sigma)]);
    
    %values = Volume.img(whiteLInd);
    %metricwhite = zeros(length(whitesurface),1);
    %for i = 1:length(whitesurface)
    %    i
    %    tic
    %    displacement = zeros(length(whiteCoords),3);
    %    displacement(:, 1) = whiteCoords(:, 1) - whitesurface(i,1);
    %    displacement(:, 2) = whiteCoords(:, 2) - whitesurface(i,2);
    %    displacement(:, 3) = whiteCoords(:, 3) - whitesurface(i,3);
    %    distance = sqrt(displacement(:, 1) .^ 2 + displacement(:, 2) .^ 2 + displacement(:, 3) .^ 2);
    %    CloseVoxInd = find(distance < ThreeDDistance);
    %    distancefromsurface = (displacement(CloseVoxInd,1) * whitenormals(i,1)) + (displacement(CloseVoxInd,2) * whitenormals(i,2)) + (displacement(CloseVoxInd,3) * whitenormals(i,3));
    %    InPlaneVoxInd = find(distancefromsurface < 0);
    %    if ~isempty(InPlaneVoxInd)
    %         distancevals = distance(CloseVoxInd(InPlaneVoxInd));
    %         weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
    %         vals = single(values(CloseVoxInd(InPlaneVoxInd)));
    %         meanvals = mean(vals);
    %         valsInd = find(vals > meanvals);
    %         weightedvals = (vals(valsInd)' * weights(valsInd))'; 
    %         metricwhite(i,:) = single(weightedvals / sum(weights(valsInd)));
    %    end                  
    %    toc
    %end
end
matlabpool close
end

