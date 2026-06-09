function roi_partialcorr_functional_connectivity(dir,results,subject,meshname,sigma,roiname,hemisphere)
%This script generates boxcarred timecourses of surface nodes and subcortical voxels, 
%calculates correlation maps from these boxcarred timecourses, and calculates the correlation
%of these correlation maps for subsequent gradient calculation

%Load in timecourses
load([dir '/ForFreeSurfer/Results/' results '_tcs'],'allgreymattertcs');
load([dir '/ForFreeSurfer/Results/' results '_dims'],'Dimensions'); %Dimensions(1) = number of left surface nodes, Dimensions(2) = number of left subcortical voxels, Dimensions(3) = number of right surface nodes, Dimensions(4) = number of right subcortical voxels
roi = gifti([dir '/ForFreeSurfer/ROIs/' hemisphere '_' roiname '_ROI.metric']);
roi = roi.cdata;
roiind = find(roi==1);
roilogic = roi == 1;
tcs = allgreymattertcs;

switch hemisphere
    case 'L'
        start=1;
        surface=Dimensions(1);
        roitcs = tcs(:,roilogic);
    case 'R'
        start=Dimensions(1)+Dimensions(2);
        surface=Dimensions(3);
        rtcs = tcs(:,start:(start+surface-1));
        roitcs = rtcs(:,roilogic);
end

roitcsmean = mean(roitcs,2);

if matlabpool('size') == 0  
    matlabpool open local
end

resid=single(zeros(size(tcs)));
parfor i=1:length(tcs)
    timecourse=tcs(:,i);
    [junk trash good] = regress(timecourse,roitcsmean);
    resid(:,i) = good;
end

zmat = FisherTransform(corrcoef(resid));

zmatsurface=zmat(start:(start+surface-1),:);
zmatroi = zmatsurface(roilogic,:);

corrmat = corrcoef(zmatroi');

corrmatmetrics=single(zeros(surface,length(roiind)));

for i=1:length(roiind)
    for k=1:length(roiind)
        j=roiind(k);
        corrmatmetrics(j,i) = corrmat(i,k);
    end
end


resultdir = [dir '/ForFreeSurfer/Results/' results '_Results/' hemisphere '_' roiname '_ROI'];
mkdir(resultdir);
mkdir([resultdir '/corrs']);
mkdir([resultdir '/metrics']);
mkdir([resultdir '/grads']);

grads = single(zeros(size(corrmatmetrics)));

parfor i=1:length(roiind) %modified i for roiind(i)
    giftimetricsave(gifti(corrmatmetrics(:,roiind(i))),[resultdir '/corrs/' num2str(roiind(i))],num2str(roiind(i)));
    giftimetricsave(gifti(zmatsurface(:,roiind(i))),[resultdir '/metrics/' zeropadstring(roiind(i),5) '_' meshname 'k_fs_LR'],zeropadstring(roiind(i),5));
    %some sort of paths error for topo and coord???
    unix(['caret_command -metric-roi-gradient ' dir '/ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.' hemisphere '.midthickness.' meshname 'k_fs_LR.coord.gii ' dir '/ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.' hemisphere '.' meshname 'k_fs_LR.topo.gii ' dir '/ForFreeSurfer/ROIs/' hemisphere '_' roiname '_ROI.metric ' resultdir '/corrs/' num2str(roiind(i)) '.metric ' resultdir '/grads/' num2str(roiind(i)) '.metric true ' num2str(sigma)]);
    grad = gifti([resultdir '/grads/' num2str(roiind(i)) '.metric']);
    grads(:,i) = grad.cdata;
end
giftimetricsave(gifti(mean(grads')'),[resultdir '/AvgGradient'],[hemisphere '_' roiname '_AvgGradient']);
matlabpool close
end
