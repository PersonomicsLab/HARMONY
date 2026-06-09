function [ ] = fMRIRibbonMapper(dir,ForFreeSurfer,hemispheresSTRING,subject,volumeTCSname,fMRIFolder,Results,FWHM,outlierdistance,depth,factor,lowerlimit)

    if matlabpool('size') == 0  
        matlabpool open local
    end

    

%Map fMRI TimeSeries to the midthickness surface with ribbon constraint
sigma = FWHM / (2 * (sqrt(2 * log(2))));
%sigma = (5/3); %REMOVE PRIOR TO FINISHING SCRIPT

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    Volumes = niigzopenforceneuro([dir '/' fMRIFolder '/' volumeTCSname]);
    if Volumes.hdr.dime.dim(5) < Volumes.hdr.dime.dim(6)
        disp('dimension bug fixing')
        Volumes.hdr.dime.dim(5) = Volumes.hdr.dime.dim(6);
        Volumes.hdr.dime.dim(6) = 1;
        niigzsave(Volumes,[dir '/data/' volumeTCSname]);
    end

    ribbon = niigzopenforceneuro([dir '/T1/ribbon']);
    ribbon = ribbon.img;
    Lgrey = zeros(size(ribbon));
    Lgrey(ribbon==3) = 1;
    Rgrey = zeros(size(ribbon));
    Rgrey(ribbon==42) = 1;
    
for h = 1:length(hemispheres(:,1))
    hemisphere = hemispheres(h,:);
    
    %grey = niigzopenforceneuro([dir '/T1/' hemisphere '_FSGrey']);
    midthickness = gifti([dir '/T1/' subject '.' hemisphere '.midthickness.native.coord.gii']);
    
    switch hemisphere
        case 'L'
            grey = Lgrey;
        case 'R'
            grey = Rgrey;
    end
    
    midthickness = midthickness.vertices;

    %bias = niigzopenforceneuro([dir '/T1/data1_bias']);
    

    greynormals = gifti([dir '/T1/' subject '.' hemisphere '.midthickness.native.vector.gii']);
    greynormals = greynormals.normals;

    thickness = gifti([dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.thickness.native.metric']);
    thickness = thickness.cdata;
    
    %curvature = gifti([dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.curvature.native.metric']);
    %curvature = curvature.cdata;
    
    %r = corrcoef(curvature,thickness)
    %p = polyfit(curvature,thickness,1)
    
    %unix(['echo ' num2str(r(1,2)) ' ' num2str(p(1,1)) ' > ' dir '/' ForFreeSurfer '/Native/left.txt']);
    
    %corrthickness = thickness - (curvature * p(1,1));
    %giftimetricsave(corrthickness',[dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.corrthickness.native'],[ subject '.' hemisphere '.corrthickness'])
    
    %corrthickness = thickness; %Don't think its worth rerunning everything because corrthickness made almost no change to the maps

    greyInd = find(grey == 1);
    greyLInd = grey == 1;
    [I J K] = ind2sub(size(grey),greyInd);

    X = (I-1 * Volumes.hdr.dime.pixdim(2)) + Volumes.hdr.hist.srow_x(4);
    Y = (J-1 * Volumes.hdr.dime.pixdim(3)) + Volumes.hdr.hist.srow_y(4);
    Z = (K-1 * Volumes.hdr.dime.pixdim(4)) + Volumes.hdr.hist.srow_z(4);

    greyCoords = [X Y Z];
    values=single(zeros(length(greyInd),size(Volumes.img,4)));
    parfor i=1:size(Volumes.img,4)
        ValueVolume=Volumes.img(:,:,:,i);
        values(:,i) = ValueVolume(greyLInd);
    end
    
    %bias = bias.img(greyLInd);
    
    stdvalues = std(values,[],2);
    meanvalues = mean(values,2);
    %stdvaluesnorm = stdvalues ./ bias;
    cov = abs(stdvalues ./ meanvalues);
    stcs = single(zeros(length(midthickness),size(values,2)));
    parfor i = 1:length(midthickness)
        i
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
                covsVoxInd = find(distance < outlierdistance);
                covs = cov(covsVoxInd);
                covsmean = mean(covs);
                covsstd = std(covs);
                upperlimit = covsmean + (covsstd * factor);
                %lowerlimit = lowerlimit;
                covss = cov(CloseVoxInd(InPlaneVoxInd));
                stdss = stdvalues(CloseVoxInd(InPlaneVoxInd));
                NotTooLowVoxInd = stdss > lowerlimit;
                NotTooHighVoxInd = covss < upperlimit;
                GoodVoxInd = NotTooLowVoxInd & NotTooHighVoxInd;
                if ~isempty(InPlaneVoxInd(GoodVoxInd))
                    distancevals = distance(CloseVoxInd(InPlaneVoxInd(GoodVoxInd)));
                    weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                    vals = single(values(CloseVoxInd(InPlaneVoxInd(GoodVoxInd)),:));
                    weightedvals = (vals' * weights)';
                    stcs(i,:) = single(weightedvals / sum(weights));
                end
            end
            %toc
        end
    end


unix(['caret_command -surface-topology-neighbors ' dir '/ForFreeSurfer/Native/' subject '.' hemisphere '.native.topo.gii ' dir '/ForFreeSurfer/Native/' subject '.' hemisphere '.neighbors_d' num2str(depth) '.native.txt -neighbor-depth ' num2str(depth)]);
neighbors = textread([dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.neighbors_d' num2str(depth) '.native.txt'],'%s','delimiter','\n','bufsize',65536);
unix(['rm ' dir '/ForFreeSurfer/Native/' subject '.' hemisphere '.neighbors_d' num2str(depth) '.native.txt'])

meanstcs = mean(stcs,2);
stdstcs = std(stcs,[],2);
covstcs = abs(stdstcs ./ meanstcs);
covstcs(isnan(covstcs)) = 0;

giftimetricsave(gifti(covstcs),[dir '/ForFreeSurfer/Native/' subject '.' hemisphere '.' volumeTCSname '_cov.native'],[subject '.' hemisphere '.' volumeTCSname '_cov']);

stcsro = stcs;
    parfor i = 1:length(midthickness)
        i
        if thickness(i) ~= 0
            nodeneighbors = str2num(neighbors{i})'+1;
            covneighbors = covstcs(nodeneighbors);
            meancov = mean(covneighbors);
            stdcov = std(covneighbors);
            NotTooSmall = covneighbors > 0;
            NotTooBig = covneighbors < (meancov + ((factor * 2) * stdcov));
            GoodNodeInd = NotTooSmall & NotTooBig;

            if (covstcs(i) == 0 || covstcs(i) > (meancov + ((factor * 2) * stdcov))) && max(GoodNodeInd) ~= 0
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
                weights = exp(-distancevals .^ 2 / (2 * sigma ^ 2));
                vals = single(stcs(nodeneighbors(GoodNodeInd),:));
                weightedvals = (vals' * weights)';
                stcsro(i,:) = single(weightedvals / sum(weights));
            end
        end
    end
    
    
meanstcsro = mean(stcsro,2);
stdstcsro = std(stcsro,[],2);
covstcsro = abs(stdstcsro ./ meanstcsro);
covstcsro(isnan(covstcsro)) = 0;

giftimetricsave(gifti(covstcsro),[dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.' volumeTCSname '_cov_ro.native'],[subject '.' hemisphere '.' volumeTCSname '_cov_ro']);

save(gifti(stcsro'),[dir '/' ForFreeSurfer '/Results/' Results '/' hemisphere '_SurfaceTimeCourses.native.gii'],'ExternalFileBinary');

%unix(['mkdir -p ' dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp']);
%unix(['caret_command -deformation-map-apply-generic-names ' dir '/ForFreeSurfer/fsaverage_LR' meshsize 'k/native2' meshsize 'k_fs_LR.' hemisphere '.deform_map METRIC_NEAREST_NODE ' dir '/' ForFreeSurfer '/Native/' subject '.' hemisphere '.corrthickness.native.metric ' dir '/' ForFreeSurfer '/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.corrthickness.' meshsize 'k_fs_LR.metric "." "." "." "." "." "." "." "." "." "." "." "." "."']);
%corrthicknessmask = gifti([dir '/' ForFreeSurfer '/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.corrthickness.' meshsize 'k_fs_LR.metric']);
%corrthicknessmask = corrthicknessmask.cdata > 0;
%i=1;
    %save(gifti(stcsro'),[dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii'],'ExternalFileBinary');
    %unix(['caret_command -deformation-map-apply-generic-names ' dir '/ForFreeSurfer/fsaverage_LR' meshsize 'k/native2' meshsize 'k_fs_LR.' hemisphere '.deform_map METRIC_AVERAGE_TILE ' dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii ' dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii "." "." "." "." "." "." "." "." "." "." "." "." "."']);
    %frames = gifti([ dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii']);
    %framesnew = single(zeros(size(frames.cdata)));
    %framesnew(corrthicknessmask,:) = frames.cdata(corrthicknessmask,:);
    %save(gifti(framesnew'),[dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii'],'ExternalFileBinary');
    %unix(['caret_command -metric-roi-smoothing ' dir '/' ForFreeSurfer '/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.midthickness.' meshsize 'k_fs_LR.coord.gii ' dir '/' ForFreeSurfer '/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.' meshsize 'k_fs_LR.topo.gii ' dir '/' ForFreeSurfer '/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.corrthickness.' meshsize 'k_fs_LR.metric ' dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii ' dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii 1 1 -sigma ' num2str(sigma)]);
    %sstcs = gifti([dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp/' num2str(i) '.gii']);
    %sstcs = sstcs.cdata;
    %unix(['rm -r ' dir '/ForFreeSurfer/Results/' results '/' hemisphere '_Temp']);
    %sstcs = framesnew;
    %save(gifti(sstcs'),[dir '/ForFreeSurfer/Results/' results '/' hemisphere '_SmoothedSurfaceTimeCourses.' meshsize 'k_fs_LR.gii'],'ExternalFileBinary');
%sstcsmean = mean(sstcs,2);
%sstcsstd = std(sstcs,[],2);
%sstcscov = abs(sstcsstd ./ sstcsmean);
%sstcscov(isnan(sstcscov)) = 0;
%giftimetricsave(gifti(sstcscov),[dir '/ForFreeSurfer/fsaverage_LR' meshsize 'k/' subject '.' hemisphere '.' volumeTCSname '_cov.' meshsize 'k_fs_LR'],[subject '.' hemisphere '.' volumeTCSname '_cov']);
end

%count = 0;
%    for i = 1:length(midthickness)
%        i
%        if thickness(i) ~= 0
%            nodeneighbors = str2num(neighbors{i})'+1;
%            covneighbors = covstcs(nodeneighbors);
%            meancov = mean(covneighbors);
%            stdcov = std(covneighbors);
%            NotTooSmall = covneighbors > 0;
%            NotTooBig = covneighbors < (meancov + ((factor * 2) * stdcov));
%            GoodNodeInd = NotTooSmall & NotTooBig;

%            if (covstcs(i) == 0 || covstcs(i) > (meancov + ((factor * 2) * stdcov))) && max(GoodNodeInd) ~= 0
%                count = count + 1;
%            end
%        end
%    end    


matlabpool close

end

%to regress b out of a
%beta=dot(a,b)/dot(b,b);
%a_reg_b = a-beta.*b;

%or to regress b out of each a is original voxelwise signal (ie let 'b' be the whole brain signal)
%beta(i) = dot(a(:,i),b(:))/dot(b(:),b(:))
%a_reg_b(:,i)=a(:,i)-beta*b(:,i);

%beta = (a * b) / (b * b) 

%Bandpass sampleFreq = 1/TR type=low loPassfreq = 0.08hz hiPassfreq = [];
%function  [filtered_signal] = filtfiltwrapper(data, loPassfreq, hiPassfreq, sampleFreq, type)
%if nargin == 5
%    [b, a]=butter(3, [(loPassfreq/sampleFreq)*2 (hiPassfreq/sampleFreq)*2],type);
%    filtered_signal = filtfilt(b, a, double(data));
%elseif nargin == 4
%    if strcmp(type,'low')
%        [b, a]=butter(3, [(loPassfreq/sampleFreq)*2],type);
%        filtered_signal = filtfilt(b, a, double(data));
%    elseif strcmp(type,'high')
%        [b, a]=butter(3, [(hiPassfreq/sampleFreq)*2],type);
%        filtered_signal = filtfilt(b, a, double(data));
%    end
%end

    

