function [corrThickleft corrThickright AllLeftmean AllRightmean] = MyelinAverageAndGradient(CommonFiles,FilePrefix,ColumnPrefix)
%Make Normalized Myelin Maps and Gradients

AllLeft = gifti([CommonFiles '/' FilePrefix '.L.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric']);
AllLeft = AllLeft.cdata;
AllRight = gifti([CommonFiles '/' FilePrefix '.R.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric']);
AllRight = AllRight.cdata;

AllLeftmeanAll = mean(AllLeft,1);
AllRightmeanAll = mean(AllRight,1);
GlobalMean = (sum(AllLeftmeanAll) + sum(AllRightmeanAll))/(size(AllLeft,2) + size(AllRight,2));

AllLeftNorm = (AllLeft ./ AllLeftmeanAll(ones(size(AllLeft,1),1),:)) * GlobalMean;
AllRightNorm = (AllRight ./ AllRightmeanAll(ones(size(AllRight,1),1),:)) * GlobalMean;
AllLeftmean = mean(AllLeftNorm,2);
AllRightmean = mean(AllRightNorm,2);

giftimetricsave(AllLeftmean,[CommonFiles '/' FilePrefix '.L.AvgNormT1DividedByT2_RemovedOutliers.164k_fs_LR'],[ColumnPrefix 'AvgNormL.T1DividedByT2_RemovedOutliers']);
giftimetricsave(AllRightmean,[CommonFiles '/' FilePrefix '.R.AvgNormT1DividedByT2_RemovedOutliers.164k_fs_LR'],[ColumnPrefix 'AvgNormR.T1DividedByT2_RemovedOutliers']);

medialwall = gifti([CommonFiles '/FS_LR/fsaverage.L+R.MedialWall.164k_fs_LR.metric']);
medialwall = medialwall.cdata;

leftmedialwall = medialwall(:,1) == 1;
rightmedialwall = medialwall(:,2) == 1;

AllLeftmean(leftmedialwall) = 0;
AllRightmean(rightmedialwall) = 0;

giftimetricsave(AllLeftmean,[CommonFiles '/' FilePrefix '.L.AvgNormMaskT1DividedByT2_RemovedOutliers.164k_fs_LR'],[ColumnPrefix 'AvgNormMaskL.T1DividedByT2_RemovedOutliers']);
giftimetricsave(AllRightmean,[CommonFiles '/' FilePrefix '.R.AvgNormMaskT1DividedByT2_RemovedOutliers.164k_fs_LR'],[ColumnPrefix 'AvgNormMaskR.T1DividedByT2_RemovedOutliers']);

unix(['caret_command -metric-smoothing ' CommonFiles '/' FilePrefix '.L.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.L.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.L.AvgNormMaskT1DividedByT2_RemovedOutliers.164k_fs_LR.metric ' CommonFiles '/' FilePrefix '.L.AvgNormMaskDilT1DividedByT2_RemovedOutliers.164k_fs_LR.metric DILATE 50 1']);
unix(['caret_command -metric-smoothing ' CommonFiles '/' FilePrefix '.R.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.R.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.R.AvgNormMaskT1DividedByT2_RemovedOutliers.164k_fs_LR.metric ' CommonFiles '/' FilePrefix '.R.AvgNormMaskDilT1DividedByT2_RemovedOutliers.164k_fs_LR.metric DILATE 50 1']);

unix(['caret_command -metric-gradient ' CommonFiles '/' FilePrefix '.L.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.L.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.L.AvgNormMaskDilT1DividedByT2_RemovedOutliers.164k_fs_LR.metric 1 NULL ' CommonFiles '/' FilePrefix '.L.AvgNormMaskDilT1DividedByT2_RemovedOutliers_grad.164k_fs_LR.metric 1 true 1']);
unix(['caret_command -metric-gradient ' CommonFiles '/' FilePrefix '.R.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.R.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.R.AvgNormMaskDilT1DividedByT2_RemovedOutliers.164k_fs_LR.metric 1 NULL ' CommonFiles '/' FilePrefix '.R.AvgNormMaskDilT1DividedByT2_RemovedOutliers_grad.164k_fs_LR.metric 1 true 1']);

leftgradient = gifti([CommonFiles '/' FilePrefix '.L.AvgNormMaskDilT1DividedByT2_RemovedOutliers_grad.164k_fs_LR.metric']);
rightgradient = gifti([CommonFiles '/' FilePrefix '.R.AvgNormMaskDilT1DividedByT2_RemovedOutliers_grad.164k_fs_LR.metric']);

leftgradient = leftgradient.cdata;
rightgradient = rightgradient.cdata;

leftgradient(leftmedialwall) = 0;
rightgradient(rightmedialwall) = 0;

giftimetricsave(leftgradient,[CommonFiles '/' FilePrefix '.L.AvgNormMaskDilT1DividedByT2_RemovedOutliers_grad_mask.164k_fs_LR'],[ColumnPrefix 'AvgNormMaskL.T1DividedByT2_RemovedOutliers_grad_mask']);
giftimetricsave(rightgradient,[CommonFiles '/' FilePrefix '.R.AvgNormMaskDilT1DividedByT2_RemovedOutliers_grad_mask.164k_fs_LR'],[ColumnPrefix 'AvgNormMaskR.T1DividedByT2_RemovedOutliers_grad_mask']);

Thickleft = gifti([CommonFiles '/' FilePrefix '.L.Avgthickness.164k_fs_LR.metric']);
Thickleft = Thickleft.cdata;
Thickright = gifti([CommonFiles '/' FilePrefix '.R.Avgthickness.164k_fs_LR.metric']);
Thickright = Thickright.cdata;

Curveleft = gifti([CommonFiles '/' FilePrefix '.L.Avgcurvature.164k_fs_LR.metric']);
Curveleft = Curveleft.cdata;
Curveright = gifti([CommonFiles '/' FilePrefix '.R.Avgcurvature.164k_fs_LR.metric']);
Curveright = Curveright.cdata;

r = corrcoef(Curveleft,Thickleft)
p = polyfit(Curveleft,Thickleft,1)

corrThickleft = Thickleft - (Curveleft * p(1,1));

r = corrcoef(Curveright,Thickright)
p = polyfit(Curveright,Thickright,1)

corrThickright = Thickright - (Curveright * p(1,1));

corrThickleft(leftmedialwall) = 0;
corrThickright(rightmedialwall) = 0;

giftimetricsave(corrThickleft,[CommonFiles '/' FilePrefix '.L.AvgMaskcorrthickness.164k_fs_LR'],[ColumnPrefix 'AvgMaskL.corrthickness']);
giftimetricsave(corrThickright,[CommonFiles '/' FilePrefix '.R.AvgMaskcorrthickness.164k_fs_LR'],[ColumnPrefix 'AvgMaskR.corrthickness']);

unix(['caret_command -metric-smoothing ' CommonFiles '/' FilePrefix '.L.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.L.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.L.AvgMaskcorrthickness.164k_fs_LR.metric ' CommonFiles '/' FilePrefix '.L.AvgMaskDilcorrthickness.164k_fs_LR.metric DILATE 50 1']);
unix(['caret_command -metric-smoothing ' CommonFiles '/' FilePrefix '.R.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.R.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.R.AvgMaskcorrthickness.164k_fs_LR.metric ' CommonFiles '/' FilePrefix '.R.AvgMaskDilcorrthickness.164k_fs_LR.metric DILATE 50 1']);

unix(['caret_command -metric-gradient ' CommonFiles '/' FilePrefix '.L.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.L.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.L.AvgMaskDilcorrthickness.164k_fs_LR.metric 1 NULL ' CommonFiles '/' FilePrefix '.L.AvgMaskDilcorrthickness_grad.164k_fs_LR.metric 1 true 1']);
unix(['caret_command -metric-gradient ' CommonFiles '/' FilePrefix '.R.midthickness.164k_fs_LR.coord.gii ' CommonFiles '/' FilePrefix '.R.164k_fs_LR.topo.gii ' CommonFiles '/' FilePrefix '.R.AvgMaskDilcorrthickness.164k_fs_LR.metric 1 NULL ' CommonFiles '/' FilePrefix '.R.AvgMaskDilcorrthickness_grad.164k_fs_LR.metric 1 true 1']);

leftgradient = gifti([CommonFiles '/' FilePrefix '.L.AvgMaskDilcorrthickness_grad.164k_fs_LR.metric']);
rightgradient = gifti([CommonFiles '/' FilePrefix '.R.AvgMaskDilcorrthickness_grad.164k_fs_LR.metric']);

leftgradient = leftgradient.cdata;
rightgradient = rightgradient.cdata;

leftgradient(leftmedialwall) = 0;
rightgradient(rightmedialwall) = 0;

giftimetricsave(leftgradient,[CommonFiles '/' FilePrefix '.L.AvgMaskDilcorrthickness_grad_mask.164k_fs_LR'],[ColumnPrefix 'AvgMaskL.corrthickness_grad_mask']);
giftimetricsave(rightgradient,[CommonFiles '/' FilePrefix '.R.AvgMaskDilcorrthickness_grad_mask.164k_fs_LR'],[ColumnPrefix 'AvgMaskR.corrthickness_grad_mask']);

end

