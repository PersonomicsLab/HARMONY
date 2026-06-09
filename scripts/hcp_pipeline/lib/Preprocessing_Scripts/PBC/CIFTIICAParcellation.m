function [ output_args ] = CIFTIICAParcellation(ICAdscalar,GoodComponentsName,LeftSurfaceName,RightSurfaceName,SubcorticalLabels,leftroi,rightroi,minsize,dlabel,borders,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

GoodComponents = load(GoodComponentsName);
LeftSurface = gifti(LeftSurfaceName);
RightSurface = gifti(RightSurfaceName);

GoodComponents = GoodComponents == 1;

unix([wbcommand ' -cifti-separate ' ICAdscalar ' COLUMN '...
    '-metric CORTEX_LEFT CORTEX_LEFT.func.gii -metric CORTEX_RIGHT CORTEX_RIGHT.func.gii '...
    '-volume ACCUMBENS_LEFT ACCUMBENS_LEFT.nii.gz -volume ACCUMBENS_RIGHT ACCUMBENS_RIGHT.nii.gz '...
    '-volume AMYGDALA_LEFT AMYGDALA_LEFT.nii.gz -volume AMYGDALA_RIGHT AMYGDALA_RIGHT.nii.gz '...
    '-volume BRAIN_STEM BRAIN_STEM.nii.gz '...
    '-volume CAUDATE_LEFT CAUDATE_LEFT.nii.gz -volume CAUDATE_RIGHT CAUDATE_RIGHT.nii.gz '...
    '-volume CEREBELLUM_LEFT CEREBELLUM_LEFT.nii.gz -volume CEREBELLUM_RIGHT CEREBELLUM_RIGHT.nii.gz '...
    '-volume DIENCEPHALON_VENTRAL_LEFT DIENCEPHALON_VENTRAL_LEFT.nii.gz -volume DIENCEPHALON_VENTRAL_RIGHT DIENCEPHALON_VENTRAL_RIGHT.nii.gz '...
    '-volume HIPPOCAMPUS_LEFT HIPPOCAMPUS_LEFT.nii.gz -volume HIPPOCAMPUS_RIGHT HIPPOCAMPUS_RIGHT.nii.gz '...
    '-volume PALLIDUM_LEFT PALLIDUM_LEFT.nii.gz -volume PALLIDUM_RIGHT PALLIDUM_RIGHT.nii.gz '...
    '-volume PUTAMEN_LEFT PUTAMEN_LEFT.nii.gz -volume PUTAMEN_RIGHT PUTAMEN_RIGHT.nii.gz '...
    '-volume THALAMUS_LEFT THALAMUS_LEFT.nii.gz -volume THALAMUS_RIGHT THALAMUS_RIGHT.nii.gz']);

CORTEX_LEFT = gifti('CORTEX_LEFT.func.gii'); CORTEX_RIGHT = gifti('CORTEX_RIGHT.func.gii');
ACCUMBENS_LEFT = read_avw('ACCUMBENS_LEFT.nii.gz'); ACCUMBENS_RIGHT = read_avw('ACCUMBENS_RIGHT.nii.gz');
AMYGDALA_LEFT = read_avw('AMYGDALA_LEFT.nii.gz'); AMYGDALA_RIGHT = read_avw('AMYGDALA_RIGHT.nii.gz');
BRAIN_STEM = read_avw('BRAIN_STEM.nii.gz'); 
CAUDATE_LEFT = read_avw('CAUDATE_LEFT.nii.gz'); CAUDATE_RIGHT = read_avw('CAUDATE_RIGHT.nii.gz');
CEREBELLUM_LEFT = read_avw('CEREBELLUM_LEFT.nii.gz'); CEREBELLUM_RIGHT = read_avw('CEREBELLUM_RIGHT.nii.gz');
DIENCEPHALON_VENTRAL_LEFT = read_avw('DIENCEPHALON_VENTRAL_LEFT.nii.gz'); DIENCEPHALON_VENTRAL_RIGHT = read_avw('DIENCEPHALON_VENTRAL_RIGHT.nii.gz');
HIPPOCAMPUS_LEFT = read_avw('HIPPOCAMPUS_LEFT.nii.gz'); HIPPOCAMPUS_RIGHT = read_avw('HIPPOCAMPUS_RIGHT.nii.gz');
PALLIDUM_LEFT = read_avw('PALLIDUM_LEFT.nii.gz'); PALLIDUM_RIGHT = read_avw('PALLIDUM_RIGHT.nii.gz');
PUTAMEN_LEFT = read_avw('PUTAMEN_LEFT.nii.gz'); PUTAMEN_RIGHT = read_avw('PUTAMEN_RIGHT.nii.gz');
THALAMUS_LEFT = read_avw('THALAMUS_LEFT.nii.gz'); THALAMUS_RIGHT = read_avw('THALAMUS_RIGHT.nii.gz');

[junk FTB_CORTEX_LEFT] = max(CORTEX_LEFT.cdata(:,GoodComponents),[],2); 
[junk FTB_CORTEX_RIGHT] = max(CORTEX_RIGHT.cdata(:,GoodComponents),[],2); 

%[L_idx L_comp] = surfconcomp(LeftSurface,FTB_CORTEX_LEFT); %,minsize);
%[R_idx R_comp] = surfconcomp(RightSurface,FTB_CORTEX_RIGHT); %,minsize);


[junk FTB_ACCUMBENS_LEFT] = max(reshape(ACCUMBENS_LEFT(:,:,:,GoodComponents),size(ACCUMBENS_LEFT,1)*size(ACCUMBENS_LEFT,2)*size(ACCUMBENS_LEFT,3),sum(GoodComponents)),[],2);
FTB_ACCUMBENS_LEFT = reshape(FTB_ACCUMBENS_LEFT,size(ACCUMBENS_LEFT,1),size(ACCUMBENS_LEFT,2),size(ACCUMBENS_LEFT,3),1);
[junk FTB_ACCUMBENS_RIGHT] = max(reshape(ACCUMBENS_RIGHT(:,:,:,GoodComponents),size(ACCUMBENS_RIGHT,1)*size(ACCUMBENS_RIGHT,2)*size(ACCUMBENS_RIGHT,3),sum(GoodComponents)),[],2);
FTB_ACCUMBENS_RIGHT = reshape(FTB_ACCUMBENS_RIGHT,size(ACCUMBENS_RIGHT,1),size(ACCUMBENS_RIGHT,2),size(ACCUMBENS_RIGHT,3),1);
[junk FTB_AMYGDALA_LEFT] = max(reshape(AMYGDALA_LEFT(:,:,:,GoodComponents),size(AMYGDALA_LEFT,1)*size(AMYGDALA_LEFT,2)*size(AMYGDALA_LEFT,3),sum(GoodComponents)),[],2);
FTB_AMYGDALA_LEFT = reshape(FTB_AMYGDALA_LEFT,size(AMYGDALA_LEFT,1),size(AMYGDALA_LEFT,2),size(AMYGDALA_LEFT,3),1);
[junk FTB_AMYGDALA_RIGHT] = max(reshape(AMYGDALA_RIGHT(:,:,:,GoodComponents),size(AMYGDALA_RIGHT,1)*size(AMYGDALA_RIGHT,2)*size(AMYGDALA_RIGHT,3),sum(GoodComponents)),[],2);
FTB_AMYGDALA_RIGHT = reshape(FTB_AMYGDALA_RIGHT,size(AMYGDALA_RIGHT,1),size(AMYGDALA_RIGHT,2),size(AMYGDALA_RIGHT,3),1);
[junk FTB_BRAIN_STEM] = max(reshape(BRAIN_STEM(:,:,:,GoodComponents),size(BRAIN_STEM,1)*size(BRAIN_STEM,2)*size(BRAIN_STEM,3),sum(GoodComponents)),[],2);
FTB_BRAIN_STEM = reshape(FTB_BRAIN_STEM,size(BRAIN_STEM,1),size(BRAIN_STEM,2),size(BRAIN_STEM,3),1);
[junk FTB_CAUDATE_LEFT] = max(reshape(CAUDATE_LEFT(:,:,:,GoodComponents),size(CAUDATE_LEFT,1)*size(CAUDATE_LEFT,2)*size(CAUDATE_LEFT,3),sum(GoodComponents)),[],2);
FTB_CAUDATE_LEFT = reshape(FTB_CAUDATE_LEFT,size(CAUDATE_LEFT,1),size(CAUDATE_LEFT,2),size(CAUDATE_LEFT,3),1);
[junk FTB_CAUDATE_RIGHT] = max(reshape(CAUDATE_RIGHT(:,:,:,GoodComponents),size(CAUDATE_RIGHT,1)*size(CAUDATE_RIGHT,2)*size(CAUDATE_RIGHT,3),sum(GoodComponents)),[],2);
FTB_CAUDATE_RIGHT = reshape(FTB_CAUDATE_RIGHT,size(CAUDATE_RIGHT,1),size(CAUDATE_RIGHT,2),size(CAUDATE_RIGHT,3),1);
[junk FTB_CEREBELLUM_LEFT] = max(reshape(CEREBELLUM_LEFT(:,:,:,GoodComponents),size(CEREBELLUM_LEFT,1)*size(CEREBELLUM_LEFT,2)*size(CEREBELLUM_LEFT,3),sum(GoodComponents)),[],2);
FTB_CEREBELLUM_LEFT = reshape(FTB_CEREBELLUM_LEFT,size(CEREBELLUM_LEFT,1),size(CEREBELLUM_LEFT,2),size(CEREBELLUM_LEFT,3),1);
[junk FTB_CEREBELLUM_RIGHT] = max(reshape(CEREBELLUM_RIGHT(:,:,:,GoodComponents),size(CEREBELLUM_RIGHT,1)*size(CEREBELLUM_RIGHT,2)*size(CEREBELLUM_RIGHT,3),sum(GoodComponents)),[],2);
FTB_CEREBELLUM_RIGHT = reshape(FTB_CEREBELLUM_RIGHT,size(CEREBELLUM_RIGHT,1),size(CEREBELLUM_RIGHT,2),size(CEREBELLUM_RIGHT,3),1);
[junk FTB_DIENCEPHALON_VENTRAL_LEFT] = max(reshape(DIENCEPHALON_VENTRAL_LEFT(:,:,:,GoodComponents),size(DIENCEPHALON_VENTRAL_LEFT,1)*size(DIENCEPHALON_VENTRAL_LEFT,2)*size(DIENCEPHALON_VENTRAL_LEFT,3),sum(GoodComponents)),[],2);
FTB_DIENCEPHALON_VENTRAL_LEFT = reshape(FTB_DIENCEPHALON_VENTRAL_LEFT,size(DIENCEPHALON_VENTRAL_LEFT,1),size(DIENCEPHALON_VENTRAL_LEFT,2),size(DIENCEPHALON_VENTRAL_LEFT,3),1);
[junk FTB_DIENCEPHALON_VENTRAL_RIGHT] = max(reshape(DIENCEPHALON_VENTRAL_RIGHT(:,:,:,GoodComponents),size(DIENCEPHALON_VENTRAL_RIGHT,1)*size(DIENCEPHALON_VENTRAL_RIGHT,2)*size(DIENCEPHALON_VENTRAL_RIGHT,3),sum(GoodComponents)),[],2);
FTB_DIENCEPHALON_VENTRAL_RIGHT = reshape(FTB_DIENCEPHALON_VENTRAL_RIGHT,size(DIENCEPHALON_VENTRAL_RIGHT,1),size(DIENCEPHALON_VENTRAL_RIGHT,2),size(DIENCEPHALON_VENTRAL_RIGHT,3),1);
[junk FTB_HIPPOCAMPUS_LEFT] = max(reshape(HIPPOCAMPUS_LEFT(:,:,:,GoodComponents),size(HIPPOCAMPUS_LEFT,1)*size(HIPPOCAMPUS_LEFT,2)*size(HIPPOCAMPUS_LEFT,3),sum(GoodComponents)),[],2);
FTB_HIPPOCAMPUS_LEFT = reshape(FTB_HIPPOCAMPUS_LEFT,size(HIPPOCAMPUS_LEFT,1),size(HIPPOCAMPUS_LEFT,2),size(HIPPOCAMPUS_LEFT,3),1);
[junk FTB_HIPPOCAMPUS_RIGHT] = max(reshape(HIPPOCAMPUS_RIGHT(:,:,:,GoodComponents),size(HIPPOCAMPUS_RIGHT,1)*size(HIPPOCAMPUS_RIGHT,2)*size(HIPPOCAMPUS_RIGHT,3),sum(GoodComponents)),[],2);
FTB_HIPPOCAMPUS_RIGHT = reshape(FTB_HIPPOCAMPUS_RIGHT,size(HIPPOCAMPUS_RIGHT,1),size(HIPPOCAMPUS_RIGHT,2),size(HIPPOCAMPUS_RIGHT,3),1);
[junk FTB_PALLIDUM_LEFT] = max(reshape(PALLIDUM_LEFT(:,:,:,GoodComponents),size(PALLIDUM_LEFT,1)*size(PALLIDUM_LEFT,2)*size(PALLIDUM_LEFT,3),sum(GoodComponents)),[],2);
FTB_PALLIDUM_LEFT = reshape(FTB_PALLIDUM_LEFT,size(PALLIDUM_LEFT,1),size(PALLIDUM_LEFT,2),size(PALLIDUM_LEFT,3),1);
[junk FTB_PALLIDUM_RIGHT] = max(reshape(PALLIDUM_RIGHT(:,:,:,GoodComponents),size(PALLIDUM_RIGHT,1)*size(PALLIDUM_RIGHT,2)*size(PALLIDUM_RIGHT,3),sum(GoodComponents)),[],2);
FTB_PALLIDUM_RIGHT = reshape(FTB_PALLIDUM_RIGHT,size(PALLIDUM_RIGHT,1),size(PALLIDUM_RIGHT,2),size(PALLIDUM_RIGHT,3),1);
[junk FTB_PUTAMEN_LEFT] = max(reshape(PUTAMEN_LEFT(:,:,:,GoodComponents),size(PUTAMEN_LEFT,1)*size(PUTAMEN_LEFT,2)*size(PUTAMEN_LEFT,3),sum(GoodComponents)),[],2);
FTB_PUTAMEN_LEFT = reshape(FTB_PUTAMEN_LEFT,size(PUTAMEN_LEFT,1),size(PUTAMEN_LEFT,2),size(PUTAMEN_LEFT,3),1);
[junk FTB_PUTAMEN_RIGHT] = max(reshape(PUTAMEN_RIGHT(:,:,:,GoodComponents),size(PUTAMEN_RIGHT,1)*size(PUTAMEN_RIGHT,2)*size(PUTAMEN_RIGHT,3),sum(GoodComponents)),[],2);
FTB_PUTAMEN_RIGHT = reshape(FTB_PUTAMEN_RIGHT,size(PUTAMEN_RIGHT,1),size(PUTAMEN_RIGHT,2),size(PUTAMEN_RIGHT,3),1);
[junk FTB_THALAMUS_LEFT] = max(reshape(THALAMUS_LEFT(:,:,:,GoodComponents),size(THALAMUS_LEFT,1)*size(THALAMUS_LEFT,2)*size(THALAMUS_LEFT,3),sum(GoodComponents)),[],2);
FTB_THALAMUS_LEFT = reshape(FTB_THALAMUS_LEFT,size(THALAMUS_LEFT,1),size(THALAMUS_LEFT,2),size(THALAMUS_LEFT,3),1);
[junk FTB_THALAMUS_RIGHT] = max(reshape(THALAMUS_RIGHT(:,:,:,GoodComponents),size(THALAMUS_RIGHT,1)*size(THALAMUS_RIGHT,2)*size(THALAMUS_RIGHT,3),sum(GoodComponents)),[],2);
FTB_THALAMUS_RIGHT = reshape(FTB_THALAMUS_RIGHT,size(THALAMUS_RIGHT,1),size(THALAMUS_RIGHT,2),size(THALAMUS_RIGHT,3),1);

%No min size for volume implemented

FTB_CORTEX_LEFT = FTB_CORTEX_LEFT + 0;
FTB_CORTEX_RIGHT = FTB_CORTEX_RIGHT + max(FTB_CORTEX_LEFT);
FTB_ACCUMBENS_LEFT(FTB_ACCUMBENS_LEFT > 0) = FTB_ACCUMBENS_LEFT(FTB_ACCUMBENS_LEFT > 0) + max(FTB_CORTEX_RIGHT);
FTB_ACCUMBENS_RIGHT(FTB_ACCUMBENS_RIGHT > 0) = FTB_ACCUMBENS_RIGHT(FTB_ACCUMBENS_RIGHT > 0) + max(max(max(max(FTB_ACCUMBENS_LEFT))));
FTB_AMYGDALA_LEFT(FTB_AMYGDALA_LEFT > 0) = FTB_AMYGDALA_LEFT(FTB_AMYGDALA_LEFT > 0) + max(max(max(max(FTB_ACCUMBENS_RIGHT))));
FTB_AMYGDALA_RIGHT(FTB_AMYGDALA_RIGHT > 0) = FTB_AMYGDALA_RIGHT(FTB_AMYGDALA_RIGHT > 0) + max(max(max(max(FTB_AMYGDALA_LEFT))));
FTB_BRAIN_STEM(FTB_BRAIN_STEM > 0) = FTB_BRAIN_STEM(FTB_BRAIN_STEM > 0) + max(max(max(max(FTB_AMYGDALA_RIGHT))));
FTB_CAUDATE_LEFT(FTB_CAUDATE_LEFT > 0) = FTB_CAUDATE_LEFT(FTB_CAUDATE_LEFT > 0) + max(max(max(max(FTB_BRAIN_STEM))));
FTB_CAUDATE_RIGHT(FTB_CAUDATE_RIGHT > 0) = FTB_CAUDATE_RIGHT(FTB_CAUDATE_RIGHT > 0) + max(max(max(max(FTB_CAUDATE_LEFT))));
FTB_CEREBELLUM_LEFT(FTB_CEREBELLUM_LEFT > 0) = FTB_CEREBELLUM_LEFT(FTB_CEREBELLUM_LEFT > 0) + max(max(max(max(FTB_CAUDATE_RIGHT))));
FTB_CEREBELLUM_RIGHT(FTB_CEREBELLUM_RIGHT > 0) = FTB_CEREBELLUM_RIGHT(FTB_CEREBELLUM_RIGHT > 0) + max(max(max(max(FTB_CEREBELLUM_LEFT))));
FTB_DIENCEPHALON_VENTRAL_LEFT(FTB_DIENCEPHALON_VENTRAL_LEFT > 0) = FTB_DIENCEPHALON_VENTRAL_LEFT(FTB_DIENCEPHALON_VENTRAL_LEFT > 0) + max(max(max(max(FTB_CEREBELLUM_RIGHT))));
FTB_DIENCEPHALON_VENTRAL_RIGHT(FTB_DIENCEPHALON_VENTRAL_RIGHT > 0) = FTB_DIENCEPHALON_VENTRAL_RIGHT(FTB_DIENCEPHALON_VENTRAL_RIGHT > 0) + max(max(max(max(FTB_DIENCEPHALON_VENTRAL_LEFT))));
FTB_HIPPOCAMPUS_LEFT(FTB_HIPPOCAMPUS_LEFT > 0) = FTB_HIPPOCAMPUS_LEFT(FTB_HIPPOCAMPUS_LEFT > 0) + max(max(max(max(FTB_DIENCEPHALON_VENTRAL_RIGHT))));
FTB_HIPPOCAMPUS_RIGHT(FTB_HIPPOCAMPUS_RIGHT > 0) = FTB_HIPPOCAMPUS_RIGHT(FTB_HIPPOCAMPUS_RIGHT > 0) + max(max(max(max(FTB_HIPPOCAMPUS_LEFT))));
FTB_PALLIDUM_LEFT(FTB_PALLIDUM_LEFT > 0) = FTB_PALLIDUM_LEFT(FTB_PALLIDUM_LEFT > 0) + max(max(max(max(FTB_HIPPOCAMPUS_RIGHT))));
FTB_PALLIDUM_RIGHT(FTB_PALLIDUM_RIGHT > 0) = FTB_PALLIDUM_RIGHT(FTB_PALLIDUM_RIGHT > 0) + max(max(max(max(FTB_PALLIDUM_LEFT))));
FTB_PUTAMEN_LEFT(FTB_PUTAMEN_LEFT > 0) = FTB_PUTAMEN_LEFT(FTB_PUTAMEN_LEFT > 0) + max(max(max(max(FTB_PALLIDUM_RIGHT))));
FTB_PUTAMEN_RIGHT(FTB_PUTAMEN_RIGHT > 0) = FTB_PUTAMEN_RIGHT(FTB_PUTAMEN_RIGHT > 0) + max(max(max(max(FTB_PUTAMEN_LEFT))));
FTB_THALAMUS_LEFT(FTB_THALAMUS_LEFT > 0) = FTB_THALAMUS_LEFT(FTB_THALAMUS_LEFT > 0) + max(max(max(max(FTB_PUTAMEN_RIGHT))));
FTB_THALAMUS_RIGHT(FTB_THALAMUS_RIGHT > 0) = FTB_THALAMUS_RIGHT(FTB_THALAMUS_RIGHT > 0) + max(max(max(max(FTB_THALAMUS_LEFT))));

disp(['Number of Parcels = ' num2str(max(max(max(max(FTB_THALAMUS_RIGHT)))))]);

FTB_VOLUME = FTB_ACCUMBENS_LEFT + FTB_ACCUMBENS_RIGHT + FTB_AMYGDALA_LEFT + FTB_AMYGDALA_RIGHT + FTB_BRAIN_STEM + FTB_CAUDATE_LEFT + FTB_CAUDATE_RIGHT + FTB_CEREBELLUM_LEFT + FTB_CEREBELLUM_RIGHT + FTB_DIENCEPHALON_VENTRAL_LEFT + FTB_DIENCEPHALON_VENTRAL_RIGHT + FTB_HIPPOCAMPUS_LEFT + FTB_HIPPOCAMPUS_RIGHT + FTB_PALLIDUM_LEFT + FTB_PALLIDUM_RIGHT + FTB_PUTAMEN_LEFT + FTB_PUTAMEN_RIGHT + FTB_THALAMUS_LEFT + FTB_THALAMUS_RIGHT;

gii = gifti(leftroi);
gii.cdata = single(FTB_CORTEX_LEFT);
save(gii,'FTB_CORTEX_LEFT.func.gii');
gii = gifti(rightroi);
gii.cdata = single(FTB_CORTEX_RIGHT);
save(gii,'FTB_CORTEX_RIGHT.func.gii');
save_avw(FTB_VOLUME,'FTB_VOLUME.nii.gz','f',[2 2 2 1]);

unix(['fslcpgeom ' SubcorticalLabels ' FTB_VOLUME.nii.gz']);

unix([wbcommand ' -metric-label-import FTB_CORTEX_LEFT.func.gii "" FTB_CORTEX_LEFT.label.gii']);
unix([wbcommand ' -metric-label-import FTB_CORTEX_RIGHT.func.gii "" FTB_CORTEX_RIGHT.label.gii']);
unix([wbcommand ' -volume-label-import FTB_VOLUME.nii.gz "" FTB_VOLUME.nii.gz']);

unix([wbcommand ' -cifti-create-label ' dlabel ' -volume FTB_VOLUME.nii.gz ' SubcorticalLabels ' -left-label FTB_CORTEX_LEFT.label.gii -roi-left ' leftroi ' -right-label FTB_CORTEX_RIGHT.label.gii -roi-right ' rightroi]);
unix([wbcommand ' -cifti-create-dense-timeseries ' borders ' -volume FTB_VOLUME.nii.gz ' SubcorticalLabels ' -left-metric FTB_CORTEX_LEFT.func.gii -roi-left ' leftroi ' -right-metric FTB_CORTEX_RIGHT.func.gii -roi-right ' rightroi]);

dlabel = ciftiopen(dlabel,wbcommand);
areas = ciftiopen(borders,wbcommand);

areas.cdata=single(zeros(length(dlabel.cdata),max(max(max(max(FTB_THALAMUS_RIGHT))))));

for i=1:max(max(max(max(FTB_THALAMUS_RIGHT))))
    areas.cdata(dlabel.cdata==i,i) = 1;
end

ciftisave(areas,borders,wbcommand);

unix([wbcommand ' -cifti-gradient ' borders ' COLUMN ' borders ' -left-surface ' LeftSurfaceName ' -right-surface ' RightSurfaceName ' -surface-presmooth 1 -volume-presmooth 1']);

unix([wbcommand ' -cifti-reduce ' borders ' SUM ' borders]);

unix(['rm CORTEX_LEFT.func.gii CORTEX_RIGHT.func.gii ACCUMBENS_LEFT.nii.gz ACCUMBENS_RIGHT.nii.gz AMYGDALA_LEFT.nii.gz AMYGDALA_RIGHT.nii.gz BRAIN_STEM.nii.gz CAUDATE_LEFT.nii.gz CAUDATE_RIGHT.nii.gz CEREBELLUM_LEFT.nii.gz CEREBELLUM_RIGHT.nii.gz DIENCEPHALON_VENTRAL_LEFT.nii.gz DIENCEPHALON_VENTRAL_RIGHT.nii.gz HIPPOCAMPUS_LEFT.nii.gz HIPPOCAMPUS_RIGHT.nii.gz PALLIDUM_LEFT.nii.gz PALLIDUM_RIGHT.nii.gz PUTAMEN_LEFT.nii.gz PUTAMEN_RIGHT.nii.gz THALAMUS_LEFT.nii.gz THALAMUS_RIGHT.nii.gz FTB_CORTEX_LEFT.func.gii FTB_CORTEX_RIGHT.func.gii FTB_VOLUME.nii.gz FTB_CORTEX_LEFT.label.gii FTB_CORTEX_RIGHT.label.gii']);

%No cleanup implemented

%[junk FTB] = max(ICAdscalar.cdata(:,GoodComponents));

%Create CIFTI Label and Borders

end

