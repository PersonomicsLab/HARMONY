function [] = MyelinSingleSubjectGradient(SubjectFolder,CommonFiles,Subject)
%Make alized Myelin Maps and Gradients

Left = gifti([SubjectFolder '/' Subject '.L.T1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric']); 
Left = Left.cdata;
Right = gifti([SubjectFolder '/' Subject '.R.T1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric']);
Right = Right.cdata;

medialwall = gifti([CommonFiles '/FS_LR/fsaverage.L+R.MedialWall.164k_fs_LR.metric']);
medialwall = medialwall.cdata;

leftmedialwall = medialwall(:,1) == 1;
rightmedialwall = medialwall(:,2) == 1;

Left(leftmedialwall) = 0;
Right(rightmedialwall) = 0;

giftimetricsave(Left,[SubjectFolder '/' Subject '.L.MaskT1DividedByT2_RemovedOutliers_s5.164k_fs_LR'],[Subject '.MaskL.T1DividedByT2_RemovedOutliers_s5']);
giftimetricsave(Right,[SubjectFolder '/' Subject '.R.MaskT1DividedByT2_RemovedOutliers_s5.164k_fs_LR'],[Subject '.MaskR.T1DividedByT2_RemovedOutliers_s5']);

unix(['caret_command -metric-smoothing ' SubjectFolder '/' Subject '.L.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.L.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.L.MaskT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric ' SubjectFolder '/' Subject '.L.MaskDilT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric DILATE 50 1']);
unix(['caret_command -metric-smoothing ' SubjectFolder '/' Subject '.R.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.R.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.R.MaskT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric ' SubjectFolder '/' Subject '.R.MaskDilT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric DILATE 50 1']);

unix(['caret_command -metric-gradient ' SubjectFolder '/' Subject '.L.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.L.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.L.MaskDilT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric 1 NULL ' SubjectFolder '/' Subject '.L.MaskDilT1DividedByT2_RemovedOutliers_s5_grad.164k_fs_LR.metric 1 true 1']);
unix(['caret_command -metric-gradient ' SubjectFolder '/' Subject '.R.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.R.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.R.MaskDilT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric 1 NULL ' SubjectFolder '/' Subject '.R.MaskDilT1DividedByT2_RemovedOutliers_s5_grad.164k_fs_LR.metric 1 true 1']);

leftgradient = gifti([SubjectFolder '/' Subject '.L.MaskDilT1DividedByT2_RemovedOutliers_s5_grad.164k_fs_LR.metric']);
rightgradient = gifti([SubjectFolder '/' Subject '.R.MaskDilT1DividedByT2_RemovedOutliers_s5_grad.164k_fs_LR.metric']);

leftgradient = leftgradient.cdata;
rightgradient = rightgradient.cdata;

leftgradient(leftmedialwall) = 0;
rightgradient(rightmedialwall) = 0;

giftimetricsave(leftgradient,[SubjectFolder '/' Subject '.L.MaskDilT1DividedByT2_RemovedOutliers_s5_grad_mask.164k_fs_LR'],[Subject '.MaskL.T1DividedByT2_RemovedOutliers_s5_grad_mask']);
giftimetricsave(rightgradient,[SubjectFolder '/' Subject '.R.MaskDilT1DividedByT2_RemovedOutliers_s5_grad_mask.164k_fs_LR'],[Subject '.MaskR.T1DividedByT2_RemovedOutliers_s5_grad_mask']);

Thickleft = gifti([SubjectFolder '/' Subject '.L.thickness.164k_fs_LR.metric']);
Thickleft = Thickleft.cdata;
Thickright = gifti([SubjectFolder '/' Subject '.R.thickness.164k_fs_LR.metric']);
Thickright = Thickright.cdata;

Curveleft = gifti([SubjectFolder '/' Subject '.L.curvature.164k_fs_LR.metric']);
Curveleft = Curveleft.cdata;
Curveright = gifti([SubjectFolder '/' Subject '.R.curvature.164k_fs_LR.metric']);
Curveright = Curveright.cdata;

r = corrcoef(Curveleft,Thickleft)
p = polyfit(Curveleft,Thickleft,1)

corrThickleft = Thickleft - (Curveleft * p(1,1));

r = corrcoef(Curveright,Thickright)
p = polyfit(Curveright,Thickright,1)

corrThickright = Thickright - (Curveright * p(1,1));

giftimetricsave(corrThickleft,[SubjectFolder '/' Subject '.L.corrthickness.164k_fs_LR'],[Subject '.L.corrthickness']);
giftimetricsave(corrThickright,[SubjectFolder '/' Subject '.R.corrthickness.164k_fs_LR'],[Subject '.R.corrthickness']);

unix(['caret_command -metric-smoothing ' SubjectFolder '/' Subject '.L.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.L.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.L.corrthickness.164k_fs_LR.metric ' SubjectFolder '/' Subject '.L.corrthickness_s5.164k_fs_LR.metric GEOGAUSS 1 1 -geo-gauss 5']);
unix(['caret_command -metric-smoothing ' SubjectFolder '/' Subject '.R.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.R.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.R.corrthickness.164k_fs_LR.metric ' SubjectFolder '/' Subject '.R.corrthickness_s5.164k_fs_LR.metric GEOGAUSS 1 1 -geo-gauss 5']);

leftsmooth = gifti([SubjectFolder '/' Subject '.L.corrthickness_s5.164k_fs_LR.metric']);
rightsmooth = gifti([SubjectFolder '/' Subject '.R.corrthickness_s5.164k_fs_LR.metric']);

leftsmooth = leftsmooth.cdata;
rightsmooth = rightsmooth.cdata;

leftsmooth(leftmedialwall) = 0;
rightsmooth(rightmedialwall) = 0;

giftimetricsave(leftsmooth,[SubjectFolder '/' Subject '.L.Maskcorrthickness_s5.164k_fs_LR'],[Subject '.MaskL.corrthickness_s5']);
giftimetricsave(rightsmooth,[SubjectFolder '/' Subject '.R.Maskcorrthickness_s5.164k_fs_LR'],[Subject '.MaskR.corrthickness_s5']);

unix(['caret_command -metric-smoothing ' SubjectFolder '/' Subject '.L.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.L.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.L.Maskcorrthickness_s5.164k_fs_LR.metric ' SubjectFolder '/' Subject '.L.MaskDilcorrthickness_s5.164k_fs_LR.metric DILATE 50 1']);
unix(['caret_command -metric-smoothing ' SubjectFolder '/' Subject '.R.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.R.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.R.Maskcorrthickness_s5.164k_fs_LR.metric ' SubjectFolder '/' Subject '.R.MaskDilcorrthickness_s5.164k_fs_LR.metric DILATE 50 1']);

unix(['caret_command -metric-gradient ' SubjectFolder '/' Subject '.L.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.L.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.L.MaskDilcorrthickness_s5.164k_fs_LR.metric 1 NULL ' SubjectFolder '/' Subject '.L.MaskDilcorrthickness_s5_grad.164k_fs_LR.metric 1 true 1']);
unix(['caret_command -metric-gradient ' SubjectFolder '/' Subject '.R.midthickness.164k_fs_LR.coord.gii ' SubjectFolder '/' Subject '.R.164k_fs_LR.topo.gii ' SubjectFolder '/' Subject '.R.MaskDilcorrthickness_s5.164k_fs_LR.metric 1 NULL ' SubjectFolder '/' Subject '.R.MaskDilcorrthickness_s5_grad.164k_fs_LR.metric 1 true 1']);

leftgradient = gifti([SubjectFolder '/' Subject '.L.MaskDilcorrthickness_s5_grad.164k_fs_LR.metric']);
rightgradient = gifti([SubjectFolder '/' Subject '.R.MaskDilcorrthickness_s5_grad.164k_fs_LR.metric']);

leftgradient = leftgradient.cdata;
rightgradient = rightgradient.cdata;

leftgradient(leftmedialwall) = 0;
rightgradient(rightmedialwall) = 0;

giftimetricsave(leftgradient,[SubjectFolder '/' Subject '.L.MaskDilcorrthickness_s5_grad_mask.164k_fs_LR'],[Subject '.MaskL.corrthickness_s5_grad_mask']);
giftimetricsave(rightgradient,[SubjectFolder '/' Subject '.R.MaskDilcorrthickness_s5_grad_mask.164k_fs_LR'],[Subject '.MaskR.corrthickness_s5_grad_mask']);

end

