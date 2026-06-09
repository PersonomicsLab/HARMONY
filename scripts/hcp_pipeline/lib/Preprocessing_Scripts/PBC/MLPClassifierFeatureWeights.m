function [AllAUC AllMSETrain AllMSETest] = MLPClassifierFeatureWeights(wbcommand,OutputClassifier,AreaNumbers,AreaNames,InputTrainDense,InputTestDense,InputFeatureMask,OutputMeanFeaturesName,OutputSTDFeaturesName,OutputCOVFeaturesName,OutputFeatureDerivativesRawName,OutputFeatureDerivativesName,OutputApproxFeatureSensitivitiesRawName,OutputApproxFeatureSensitivitiesName,OutputFeatureDerivativesROIName,OutputFeatureDerivativesGradName,OutputApproxFeatureSensitivitiesROIName,FeatureFileNames,OutputStatsName,hiddenfile)

FeatureCategories=load(InputFeatureMask);

FirstVisuotopicFeature=max(FeatureCategories);
hidden=load(hiddenfile);
%num_task_maps=20;

fid = fopen(AreaNumbers);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
AreaNumbers = txtfileArray;
clear txtfileArray;

fid = fopen(AreaNames);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
AreaNames = txtfileArray;
clear txtfileArray;

fid = fopen(FeatureFileNames);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
FeatureFileNames = txtfileArray;
clear txtfileArray;


OutputMeanFeatures=ciftiopen(OutputMeanFeaturesName,wbcommand);
OutputSTDFeatures=ciftiopen(OutputSTDFeaturesName,wbcommand);
OutputCOVFeatures=ciftiopen(OutputCOVFeaturesName,wbcommand);
OutputFeatureDerivativesRaw=ciftiopen(OutputFeatureDerivativesRawName,wbcommand);
OutputFeatureDerivatives=ciftiopen(OutputFeatureDerivativesName,wbcommand);
OutputFeatureDerivativesROI=ciftiopen(OutputFeatureDerivativesROIName,wbcommand);
OutputFeatureDerivativesGrad=ciftiopen(OutputFeatureDerivativesGradName,wbcommand);
OutputApproxFeatureSensitivitiesRaw=ciftiopen(OutputApproxFeatureSensitivitiesRawName,wbcommand);
OutputApproxFeatureSensitivities=ciftiopen(OutputApproxFeatureSensitivitiesName,wbcommand);
OutputApproxFeatureSensitivitiesROI=ciftiopen(OutputApproxFeatureSensitivitiesROIName,wbcommand);
OutputStats=ciftiopen(OutputStatsName,wbcommand);

two=1+1;

fid = fopen(InputTrainDense);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
num_train=length(txtfileArray);
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
num_GO=size(dscalar.cdata,1);
num_feat=size(dscalar.cdata,2);
training_data=single(zeros(size(dscalar.cdata,1),size(dscalar.cdata,2),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    training_data(:,:,i)=dscalar.cdata;
end
clear txtfileArray;
fid = fopen(InputTestDense);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};
num_test=length(txtfileArray);
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
test_data=single(zeros(size(dscalar.cdata,1),size(dscalar.cdata,2),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    test_data(:,:,i)=dscalar.cdata;
end
clear txtfileArray;

data=cat(3,training_data,test_data);
mean_data=mean(data,3);
mean_features=mean(mean_data,1);
std_features=squeeze(mean(std(data,[],1),3));
%FeatureCategories=[repmat(1,1,1) repmat(2,1,1) repmat(3,1,num_task_maps) repmat(4,1,num_feat-(1+1+num_task_maps+3+8)) repmat(5,1,3) repmat(6,1,8)];
%std_featuresCatMedian=[repmat(median(std_features(FeatureCategories==1)),1,1) repmat(median(std_features(FeatureCategories==2)),1,1) repmat(median(std_features(FeatureCategories==3)),1,num_task_maps) repmat(median(std_features(FeatureCategories==4)),1,num_feat-(1+1+num_task_maps+3+8)) repmat(median(std_features(FeatureCategories==5)),1,3) repmat(median(std_features(FeatureCategories==6)),1,8)];
std_featuresCatMedian=FeatureCategories*0;
for f=1:max(FeatureCategories)
    std_featuresCatMedian(FeatureCategories==f)=median(std_features(FeatureCategories==f));
end
real_std_features=squeeze(mean(std(data(:,:,1:num_train),[],1),3))./std_features;

norm_data_train=(data(:,:,1:num_train)-repmat(mean_features,num_GO,1,num_train))./repmat(std_features,num_GO,1,num_train);
OutputMeanFeatures.cdata=squeeze(mean(norm_data_train,3));
OutputSTDFeatures.cdata=squeeze(std(norm_data_train,[],3));
OutputCOVFeatures.cdata=OutputSTDFeatures.cdata./OutputMeanFeatures.cdata;

for i=1:length(FeatureFileNames)
    if exist([OutputClassifier '/Features/Norm_' num2str(i) '_' FeatureFileNames{i} '.dscalar.nii'],'file') == 0
        FeatureData=ciftiopen([OutputClassifier '/Features/Reg_' num2str(i) '_' FeatureFileNames{i} '.dscalar.nii'],wbcommand);
        FeatureData.cdata=squeeze(norm_data_train(:,i,:));
        ciftisave(FeatureData,[OutputClassifier '/Features/Norm_' num2str(i) '_' FeatureFileNames{i} '.dscalar.nii'],wbcommand);
    end
end
%RevScores=single(zeros(length(AreaNames),num_feat));
%Bias=single(zeros(length(AreaNames),1));
RawDerivatives=single(zeros(length(AreaNames),num_feat));
RawApproxSensitivity=single(zeros(length(AreaNames),num_feat));
Derivatives=single(zeros(length(AreaNames),num_feat));
ApproxSensitivity=single(zeros(length(AreaNames),num_feat));
ROIDerivatives=single(zeros(length(AreaNames),num_feat));
GradDerivatives=single(zeros(length(AreaNames),num_feat));
ROIApproxSensitivity=single(zeros(length(AreaNames),num_feat));
Stats=single(zeros(length(AreaNames),2));

%Loop Start
for h=1:length(hidden)
    for i=1:length(AreaNumbers)
        Area=str2num(AreaNumbers{i,1});
        Area
        AreaName=AreaNames{Area,1};

        if Area ~=1
            AreaFeatureMask=FeatureCategories<=(max(FeatureCategories));
        else
            AreaFeatureMask=FeatureCategories<FirstVisuotopicFeature;
        end

        load([OutputClassifier '/' num2str(Area) '_' AreaName '_' num2str(hidden(h)) '.mat'],'ROI','DilROI','outputMean','outputMeanGrad','out_weights1','weights1','AUC','MSE');

        roi_std_features=squeeze(mean(std(data(DilROI.cdata==1,:,1:num_train),[],1),3))./std_features;

        Stats(Area,:)=[AUC(length(AUC)-1,1) 1-MSE{1,1}(length(MSE{1,1})-1,2)];

        %a = 1;
        %b = 1/10;

        %tolerance=0.01;
        %IdealOutput=[1-tolerance 0+tolerance ; 0+tolerance 1-tolerance];
        %vo=(log(1./IdealOutput-1))/-a;
        %yh=(vo)*pinv(out_weights1);
        %vh=real(atanh((yh)/a)/b);
        %node=vh*pinv(weights1);
        %RevScores(i,AreaFeatureMask)=node(1,2:end);
        %Bias(i)=node(1,1);
        %NormFeatures=(abs(RevScores)/sum(abs(RevScores)))*100;
        RawDerivatives(Area,AreaFeatureMask)=outputMean;
        Derivatives(Area,AreaFeatureMask)=outputMean.*real_std_features(AreaFeatureMask); 
        ROIDerivatives(Area,AreaFeatureMask)=outputMean.*roi_std_features(AreaFeatureMask); %ROI std features
        GradDerivatives(Area,AreaFeatureMask)=outputMeanGrad; %ROI std features
        combine_weights=abs(weights1(2:end,2:end))*abs(out_weights1(2:end,:));
        RawApproxSensitivity(Area,AreaFeatureMask)=combine_weights(:,1)';
        ApproxSensitivity(Area,AreaFeatureMask)=combine_weights(:,1)'.*real_std_features(AreaFeatureMask); 
        ROIApproxSensitivity(Area,AreaFeatureMask)=combine_weights(:,1)'.*roi_std_features(AreaFeatureMask); %ROI std features
    end
    %Loop End
    OutputFeatureDerivativesRaw.cdata=RawDerivatives;
    OutputFeatureDerivatives.cdata=Derivatives;
    OutputFeatureDerivativesROI.cdata=ROIDerivatives;
    OutputFeatureDerivativesGrad.cdata=GradDerivatives;
    OutputApproxFeatureSensitivitiesRaw.cdata=RawApproxSensitivity;
    OutputApproxFeatureSensitivities.cdata=ApproxSensitivity;
    OutputApproxFeatureSensitivitiesROI.cdata=ROIApproxSensitivity;
    OutputStats.cdata=Stats;

    %NormRevScores=RevScores./repmat(mean(abs(RevScores),2),1,size(RevScores,2));
    ciftisave(OutputMeanFeatures,OutputMeanFeaturesName,wbcommand);
    ciftisave(OutputSTDFeatures,OutputSTDFeaturesName,wbcommand);
    ciftisave(OutputCOVFeatures,OutputCOVFeaturesName,wbcommand);
    ciftisave(OutputFeatureDerivativesRaw,OutputFeatureDerivativesRawName,wbcommand);
    ciftisave(OutputFeatureDerivatives,OutputFeatureDerivativesName,wbcommand);
    ciftisave(OutputFeatureDerivativesROI,OutputFeatureDerivativesROIName,wbcommand);
    ciftisave(OutputFeatureDerivativesGrad,OutputFeatureDerivativesGradName,wbcommand);
    ciftisave(OutputApproxFeatureSensitivitiesROI,OutputApproxFeatureSensitivitiesROIName,wbcommand);
    ciftisave(OutputApproxFeatureSensitivitiesRaw,OutputApproxFeatureSensitivitiesRawName,wbcommand);
    ciftisavereset(OutputStats,OutputStatsName,wbcommand);
    unix([wbcommand ' -set-map-names ' OutputStatsName ' -map 1 AUC -map 2 1-MSE']);
    end

end

