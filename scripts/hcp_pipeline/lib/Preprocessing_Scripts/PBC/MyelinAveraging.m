function [ output_args ] = untitled( input_args )
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

%AllLeft = gifti('NAMIC_MyelinMapping.L.AllT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric');
AllLeft = gifti('CCNMD_MyelinMapping.L.AllT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric');
AllLeft = AllLeft.cdata;
%AllRight = gifti('NAMIC_MyelinMapping.R.AllT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric');
AllRight = gifti('CCNMD_MyelinMapping.R.AllT1DividedByT2_RemovedOutliers_s5.164k_fs_LR.metric');
AllRight = AllRight.cdata;

AllLeftmeanAll = mean(AllLeft,1);
AllRightmeanAll = mean(AllRight,1);
GlobalMean = (sum(AllLeftmeanAll) + sum(AllRightmeanAll))/(size(AllLeft,2) + size(AllRight,2));

AllLeftNorm = (AllLeft ./ AllLeftmeanAll(ones(size(AllLeft,1),1),:)) * GlobalMean;
AllRightNorm = (AllRight ./ AllRightmeanAll(ones(size(AllRight,1),1),:)) * GlobalMean;
AllLeftmean = mean(AllLeftNorm,2);
AllRightmean = mean(AllRightNorm,2);
AllLeftstd = std(AllLeftNorm')';
AllRightstd = std(AllRightNorm')';
AllLeftUpper = AllLeftmean + AllLeftstd;
AllLeftLower = AllLeftmean - AllLeftstd;
AllRightUpper = AllRightmean + AllRightstd;
AllRightLower = AllRightmean - AllRightstd;
AllLeftNormLogical = (AllLeftNorm < AllLeftUpper(:, ones(size(AllLeftNorm,2),1))) & (AllLeftNorm > AllLeftLower(:, ones(size(AllLeftNorm,2),1)));
AllRightNormLogical = (AllRightNorm < AllRightUpper(:, ones(size(AllRightNorm,2),1))) & (AllRightNorm > AllRightLower(:, ones(size(AllRightNorm,2),1)));
AllLeftNormExmean = single(zeros(length(AllLeftNorm),1));
for i = 1:length(AllLeftNorm)
    AllLeftNormExmean(i) = sum(AllLeftNorm(i,AllLeftNormLogical(i,:))) / length(AllLeftNorm(i,AllLeftNormLogical(i,:)));
end
nan_locations = find(isnan(AllLeftNormExmean));
AllLeftNormExmean(nan_locations) = 0;
%giftimetricsave(gifti(AllLeftNormExmean),'NAMIC_MyelinMapping.L.AvgNormExT1DividedByT2_RemovedOutliers_s5.164k_fs_LR','NAMIC_AvgNormExL.T1DividedByT2_RemovedOutliers_s5');
giftimetricsave(gifti(AllLeftNormExmean),'CCNMD_MyelinMapping.L.AvgNormExT1DividedByT2_RemovedOutliers_s5.164k_fs_LR','CCNMD_AvgNormExL.T1DividedByT2_RemovedOutliers_s5');
AllRightNormExmean = single(zeros(length(AllRightNorm),1));
for i = 1:length(AllRightNorm)
    AllRightNormExmean(i) = sum(AllRightNorm(i,AllRightNormLogical(i,:))) / length(AllRightNorm(i,AllRightNormLogical(i,:)));
end
nan_locations = find(isnan(AllRightNormExmean));
AllRightNormExmean(nan_locations) = 0;
%giftimetricsave(gifti(AllRightNormExmean),'NAMIC_MyelinMapping.R.AvgNormExT1DividedByT2_RemovedOutliers_s5.164k_fs_LR','NAMIC_AvgNormExR.T1DividedByT2_RemovedOutliers_s5');
giftimetricsave(gifti(AllRightNormExmean),'CCNMD_MyelinMapping.R.AvgNormExT1DividedByT2_RemovedOutliers_s5.164k_fs_LR','CCNMD_AvgNormExR.T1DividedByT2_RemovedOutliers_s5');

AllLeftCOV = AllLeftstd ./ AllLeftmean;
nan_locations = find(isnan(AllLeftCOV));
AllLeftCOV(nan_locations) = 0;

AllRightCOV = AllRightstd ./ AllRightmean;
nan_locations = find(isnan(AllRightCOV));
AllRightCOV(nan_locations) = 0;

giftimetricsave(gifti(AllLeftCOV),'CCNMD_MyelinMapping.L.COVNormT1DividedByT2_RemovedOutliers_s5.164k_fs_LR','CCNMD_COVNormL.T1DividedByT2_RemovedOutliers_s5');
giftimetricsave(gifti(AllRightCOV),'CCNMD_MyelinMapping.R.COVNormT1DividedByT2_RemovedOutliers_s5.164k_fs_LR','CCNMD_COVNormR.T1DividedByT2_RemovedOutliers_s5');




%AllLeft = gifti('NAMIC_MyelinMapping.L.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllLeft = gifti('CCNMD_MyelinMapping.L.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllLeft = AllLeft.cdata;
%AllRight = gifti('NAMIC_MyelinMapping.R.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllRight = gifti('CCNMD_MyelinMapping.R.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllRight = AllRight.cdata;

AllLeftmeanAll = mean(AllLeft,1);
AllRightmeanAll = mean(AllRight,1);
GlobalMean = (sum(AllLeftmeanAll) + sum(AllRightmeanAll))/(size(AllLeft,2) + size(AllRight,2));

AllLeftNorm = (AllLeft ./ AllLeftmeanAll(ones(size(AllLeft,1),1),:)) * GlobalMean;
AllRightNorm = (AllRight ./ AllRightmeanAll(ones(size(AllRight,1),1),:)) * GlobalMean;
AllLeftmean = mean(AllLeftNorm,2);
AllRightmean = mean(AllRightNorm,2);
AllLeftstd = std(AllLeftNorm')';
AllRightstd = std(AllRightNorm')';
AllLeftUpper = AllLeftmean + AllLeftstd;
AllLeftLower = AllLeftmean - AllLeftstd;
AllRightUpper = AllRightmean + AllRightstd;
AllRightLower = AllRightmean - AllRightstd;
AllLeftNormLogical = (AllLeftNorm < AllLeftUpper(:, ones(size(AllLeftNorm,2),1))) & (AllLeftNorm > AllLeftLower(:, ones(size(AllLeftNorm,2),1)));
AllRightNormLogical = (AllRightNorm < AllRightUpper(:, ones(size(AllRightNorm,2),1))) & (AllRightNorm > AllRightLower(:, ones(size(AllRightNorm,2),1)));
AllLeftNormExmean = single(zeros(length(AllLeftNorm),1));
for i = 1:length(AllLeftNorm)
    AllLeftNormExmean(i) = sum(AllLeftNorm(i,AllLeftNormLogical(i,:))) / length(AllLeftNorm(i,AllLeftNormLogical(i,:)));
end
nan_locations = find(isnan(AllLeftNormExmean));
AllLeftNormExmean(nan_locations) = 0;
%giftimetricsave(gifti(AllLeftNormExmean),'NAMIC_MyelinMapping.L.AvgNormExT1DividedByT2_RemovedOutliers.164k_fs_LR','NAMIC_AvgNormExL.T1DividedByT2_RemovedOutliers');
giftimetricsave(gifti(AllLeftNormExmean),'CCNMD_MyelinMapping.L.AvgNormExT1DividedByT2_RemovedOutliers.164k_fs_LR','CCNMD_AvgNormExL.T1DividedByT2_RemovedOutliers');
AllRightNormExmean = single(zeros(length(AllRightNorm),1));
for i = 1:length(AllRightNorm)
    AllRightNormExmean(i) = sum(AllRightNorm(i,AllRightNormLogical(i,:))) / length(AllRightNorm(i,AllRightNormLogical(i,:)));
end
nan_locations = find(isnan(AllRightNormExmean));
AllRightNormExmean(nan_locations) = 0;
%giftimetricsave(gifti(AllRightNormExmean),'NAMIC_MyelinMapping.R.AvgNormExT1DividedByT2_RemovedOutliers.164k_fs_LR','NAMIC_AvgNormExR.T1DividedByT2_RemovedOutliers');
giftimetricsave(gifti(AllRightNormExmean),'CCNMD_MyelinMapping.R.AvgNormExT1DividedByT2_RemovedOutliers.164k_fs_LR','CCNMD_AvgNormExR.T1DividedByT2_RemovedOutliers');


%AllLeft = gifti('NAMIC_MyelinMapping.L.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllLeft = gifti('CCNMD_MyelinMapping.L.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllLeft = AllLeft.cdata;
%AllRight = gifti('NAMIC_MyelinMapping.R.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllRight = gifti('CCNMD_MyelinMapping.R.AllT1DividedByT2_RemovedOutliers.164k_fs_LR.metric');
AllRight = AllRight.cdata;

AllLeftmeanAll = mean(AllLeft,1);
AllRightmeanAll = mean(AllRight,1);
GlobalMean = (sum(AllLeftmeanAll) + sum(AllRightmeanAll))/(size(AllLeft,2) + size(AllRight,2));

AllLeftNorm = (AllLeft ./ AllLeftmeanAll(ones(size(AllLeft,1),1),:)) * GlobalMean;
AllRightNorm = (AllRight ./ AllRightmeanAll(ones(size(AllRight,1),1),:)) * GlobalMean;
AllLeftmean = mean(AllLeftNorm,2);
AllRightmean = mean(AllRightNorm,2);

giftimetricsave(gifti(AllLeftmean),'CCNMD_MyelinMapping.L.AvgNormT1DividedByT2_RemovedOutliers.164k_fs_LR','CCNMD_AvgNormL.T1DividedByT2_RemovedOutliers');
giftimetricsave(gifti(AllRightmean),'CCNMD_MyelinMapping.R.AvgNormT1DividedByT2_RemovedOutliers.164k_fs_LR','CCNMD_AvgNormR.T1DividedByT2_RemovedOutliers');




