dir = ['/media/2TBB/Connectome_Project/MinnFall09Data']
hemispheres = 'L';
subject = 'ac_9_16_09_Minn'
InputName = 'fcMRI1.5mm_Preprocessed_Timecourse_1.5mm_s2mmFWHM'
results = 'Thalamus_Test'
if matlabpool('size') == 0
matlabpool open
end
dir = [ dir '/' subject ]
timevol = niigzopen([dir '/data/' InputName]);
fcMRI_Mask = niigzopen([dir '/ForFreeSurfer/ROIs/L_Thalamus_ROI.1.5']);
fcMRI_MaskInd = fcMRI_Mask.img == 1;
reshapetime = reshape(timevol.img, size(timevol.img, 1) * size(timevol.img, 2) * size(timevol.img, 3), size(timevol.img, 4));
wholebraintc = single(reshapetime(fcMRI_MaskInd, :)');
clear reshapetime timevol
resultdir = [dir '/ForFreeSurfer/Results/L_' results '_Results']
surface = gifti([dir '/ForFreeSurfer/PALS18K/Human.' subject '.L.midthickness.18434.coord.gii']);
nodes = surface.vertices;
seednodetcs = single(zeros(length(nodes),size(wholebraintc,1)));
for i = 0:size(wholebraintc,1)-1
if i <= 9
ZEROES = '000';
elseif i >= 10 && i <= 99
ZEROES = '00';
elseif i >= 100 && i <= 999
ZEROES = '0';
elseif i >= 1000
ZEROES = '';
end
seednodetcsf = gifti([resultdir '/TimeCourses/Vol' ZEROES num2str(i) '.gii']);
seednodetcs(:,i+1) = single(seednodetcsf.cdata);
end
nodesandvoxels = [seednodetcs' wholebraintc];
seedvoxels = wholebraintc';
fcMRIs = single(zeros(size(seedvoxels,1),length(nodesandvoxels)));
parfor i = 1:size(seedvoxels,1)
timecourse = seedvoxels(i,:)';
r = corr(nodesandvoxels,timecourse);
z = FisherTransform(r');
fcMRIs(i,:) = single(z);
end
[rhomat] = corrcoef(fcMRIs');
imagesc(rhomat);
parfor i = 1:size(seedvoxels,1)
fcMRI = fcMRI_Mask;
fcMRI.img(fcMRI_MaskInd) = rhomat(i,:);
if i <= 9
ZEROESII = '00';
elseif i >= 10 && i <= 99
ZEROESII = '0';
elseif i >= 100
ZEROESII = '';
end
fcMRIname = [resultdir '/CorrVoxels/Vol' num2str(ZEROESII) num2str(i)];
niigzsave(fcMRI,fcMRIname);
end
save([resultdir '/rhomat'],'rhomat')
save([resultdir '/fcMRIs'],'fcMRIs')