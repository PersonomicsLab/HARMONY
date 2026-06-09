function [AllAUC AllMSETrain, AllMSETest] = TrainMLPClassifier(Type,InputTrainDense,InputTestDense,InputTrainDistortion,InputTestDistortion,InputTrainDenseGrad,InputTestDenseGrad,InputParcellation,InputIndividualParcellationTrain,InputIndividualParcellationTest,InputIndividualGroupParcellation,Surface,VertexAreas,SurfaceROI,wbcommand,OutputClassifier,area,AreaName,InputTrainNames,InputTestNames,InputFeatureNames,InputFeatureMask,hiddenfile)
%FIX=1; %%%
rng('shuffle');

MinPercentSize=0.33; %in decimal form
MaxPercentSize=3; %in decimal form

%load([OutputClassifier '/Performance.mat']);
start=1;
%start=50;
Distance=30; %In mm
OutlierCheckdistance=5; %In mm
%OutlierSubjectPercentile=10;
dSubjectThresh=2;
aSubjectThresh=0.93;
WeightsSTDThresh=2.6;
NumMissingFeatures=0;
VertexFeatureValueSTDThresh=2.1;

%FirstVisuotopicFeature=12;

FeatureCategories=load(InputFeatureMask);

FirstVisuotopicFeature=max(FeatureCategories);

%num_task_maps=20;

SurfaceROI=gifti(SurfaceROI);
SurfaceROI=sum(SurfaceROI.cdata);

InputParcellation = ciftiopen(InputParcellation,wbcommand);

if strcmp(Type,'Individual')
    InputIndividualParcellationTrain = ciftiopen(InputIndividualParcellationTrain,wbcommand);
    InputIndividualParcellationTest = ciftiopen(InputIndividualParcellationTest,wbcommand);  
    InputIndividualGroupParcellation = ciftiopen(InputIndividualGroupParcellation,wbcommand);  
end

numAreas=max(InputParcellation.cdata);


fid = fopen(InputTrainDistortion);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
if ~isempty(strfind(Surface,'.L.'))
    hemisphereword='left';
    SurfaceROI=[1:1:SurfaceROI];
elseif ~isempty(strfind(Surface,'.R.'))
    hemisphereword='right';
    SurfaceROI=[(length(dscalar.cdata)-SurfaceROI+1):1:length(dscalar.cdata)];
end
training_distortion=single(zeros(length(SurfaceROI),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    training_distortion(:,i)=dscalar.cdata(SurfaceROI,1);
end
clear txtfileArray;

fid = fopen(InputTestDistortion);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
test_distortion=single(zeros(length(SurfaceROI),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    test_distortion(:,i)=dscalar.cdata(SurfaceROI,1);
end
clear txtfileArray;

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

fid = fopen(InputTrainDenseGrad);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
training_grad=single(zeros(size(dscalar.cdata,1),size(dscalar.cdata,2),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    training_grad(:,:,i)=dscalar.cdata;
end
clear txtfileArray;
fid = fopen(InputTestDenseGrad);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
test_grad=single(zeros(size(dscalar.cdata,1),size(dscalar.cdata,2),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    test_grad(:,:,i)=dscalar.cdata;
end
clear txtfileArray;

hidden=load(hiddenfile);
h=1;

ROI=InputParcellation;
ROI.cdata=InputParcellation.cdata * 0;   
ROI.cdata(InputParcellation.cdata==area,:)=1;
ciftisavereset(ROI,[OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii'],wbcommand);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii COLUMN ' num2str(Distance) ' ' num2str(Distance) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_DilROI.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);
unix([wbcommand ' -cifti-math "(ROI - 1) * -1" ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI.dscalar.nii -var ROI ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii']);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii COLUMN ' num2str(1) ' ' num2str(1) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI1.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI.dscalar.nii COLUMN ' num2str(1) ' ' num2str(1) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI1.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);
unix([wbcommand ' -cifti-math "ROIOne - ((invROIOne - 1) * -1)" ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_BorderROI.dscalar.nii -var ROIOne ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI1.dscalar.nii -var invROIOne ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI1.dscalar.nii']);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii COLUMN ' num2str(OutlierCheckdistance) ' ' num2str(OutlierCheckdistance) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_miniDilROI.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);

DilROI=ciftiopen([OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_DilROI.dscalar.nii'],wbcommand);
BorderROI=ciftiopen([OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_BorderROI.dscalar.nii'],wbcommand);
miniDilROI=ciftiopen([OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_miniDilROI.dscalar.nii'],wbcommand);
DilROIBorderROI=BorderROI.cdata(DilROI.cdata==1,:);
unix(['rm ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_DilROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI1.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI1.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_BorderROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_miniDilROI.dscalar.nii']);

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
std_features=std_featuresCatMedian;

real_std_features=squeeze(mean(std(data(:,:,1:num_train),[],1),3))./std_features;
roi_std_features=squeeze(mean(std(data(DilROI.cdata==1,:,1:num_train),[],1),3))./std_features;

if area ~=1
    AreaFeatureMask=FeatureCategories<(max(FeatureCategories)+1);
else
    AreaFeatureMask=FeatureCategories<FirstVisuotopicFeature;
end

if strcmp(Type,'Group')
    individualdistortionplane=2.^abs([training_distortion test_distortion]);
    d=mean(individualdistortionplane(ROI.cdata==1,:),1);
    dSubjects=find(d<dSubjectThresh);
    Classes=repmat(((ROI.cdata-2)*-1),1,num_train+num_test);
elseif strcmp(Type,'Individual')
    InputIndividualParcellation=[InputIndividualParcellationTrain.cdata InputIndividualParcellationTest.cdata];
    ROIs=InputIndividualParcellation*0;
    ROIs(InputIndividualParcellation==area)=1;
    %dSubjects=find(((sum(ROIs,1)>(sum(ROI.cdata,1)*MinPercentSize))) & (sum(ROIs,1)<((sum(ROI.cdata,1)*MaxPercentSize)))>0);
    pSubjects=find(((sum(ROIs,1)<(sum(ROI.cdata,1)*MinPercentSize))) | (sum(ROIs,1)>((sum(ROI.cdata,1)*MaxPercentSize)))>0);
    ROIs(:,pSubjects)=0;
    ROIs(InputIndividualGroupParcellation.cdata==area,pSubjects)=1;
    dSubjects=[1:size(InputIndividualParcellation,2)];
    Classes=(ROIs-2)*-1;
end

if strcmp(Type,'Group')
    numruns=3;
elseif strcmp(Type,'Individual')
    numruns=1;
end

%if FIX == 1 %%%
%    numruns=1; %%%
%end %%%

%create classifier ROI and desired labels
%hidden=round(logspace(log10(2),log10(200),30));
%hidden=[4 5 6 7 8 9 10 11 12 13 14 15]; %9
%hidden=8;
weight_ini = 0.1;
for h=1:length(hidden)
    %h=1;
    
    for i=1:numruns %Run interations of classifier
        disp(['hidden=' num2str(hidden(h))]);
        disp('Start');
        disp(['area=' num2str(area)]);
        disp([AreaName]);
        disp(['i=' num2str(i)]);

        if i~=2
            Subjects=dSubjects;
        else
            %Ms=[0.9:0.01:1];
            %for m=1:length(Ms)
            %    aSubjectThresh=Ms(m);
            %WeightsSTDThreshes=[0.1:0.1:4];
            %for l=1:length(WeightsSTDThreshes)
            %Threshes=[0.1:0.1:4];
            %WeightsSTDThresh=WeightsSTDThreshes(l)
            %for k=1:length(Threshes)
                %VertexFeatureValueSTDThresh=Threshes(k);
                ImportantFeaturesMask=Weights>(std(Weights)*WeightsSTDThresh);
                disp(['important features: ' num2str(find(ImportantFeaturesMask==1))]);
                CheckAlignData=data(miniDilROI.cdata==1,ImportantFeaturesMask,:);
                Medians=median(CheckAlignData,3);
                STDs=mean(std(CheckAlignData,[],3),1);
                CheckAlignDataMask=CheckAlignData.*0;
                CheckAlignDataMask((CheckAlignData>repmat((Medians-(VertexFeatureValueSTDThresh*repmat(STDs,sum(miniDilROI.cdata==1),1))),1,1,num_train+num_test) .* (CheckAlignData<repmat((Medians+(VertexFeatureValueSTDThresh*repmat(STDs,sum(miniDilROI.cdata==1),1))),1,1,num_train+num_test))))=1;
                CheckAlignDataMaskSum=squeeze(mean(CheckAlignDataMask,2));
                CheckAlignDataMaskSumMask=CheckAlignDataMaskSum.*0;
                CheckAlignDataMaskSumMask(CheckAlignDataMaskSum>=((sum(ImportantFeaturesMask)-NumMissingFeatures)/sum(ImportantFeaturesMask)))=1;
                CheckAlignDataMaskSumMaskMean=mean(CheckAlignDataMaskSumMask,1);
                aSubjects=find(CheckAlignDataMaskSumMaskMean>aSubjectThresh);
                %BadSubs=[3 7 20 26 37 49 57 58 60 67 68 77 83 101 107 111 113 117 118 132 145 152 160 172 178 192 195 204]; %Classified for 55b (12)
                %BadSubs=[5 12 18 22 23 30 31 32 41 47 59 62 69 72 73 87 88 92 97 105 113 115 116 121 123 126 129 131 139 146 149 150 151 163 164 165 196 205 206 209]; %Classified for MSTv (2)
                %CN=aSubjects(aSubjects<=num_train);
                %CP=setdiff([1:1:num_train],CN);
                %TP=BadSubs;
                %TN=setdiff([1:1:num_train],TP);
                %FN=setdiff(TP,CP);
                %FP=setdiff(TN,CN);
                %TPR=length(TP)/length([TP FN]);
                %TNR=length(TN)/length([TN FP]);
                %Var(:,k)=[Threshes(k) ; TPR ; TNR];
                %Var(:,m)=[Ms(m) ; TPR ; TNR ; (TPR + TNR)/2];
                %VarII(l,k)=(length(FN)+length(FP))/2;
                %VarII(l,k)=(TPR+TNR)/2;
            %end
            %Var
            %end
            %imagesc(VarII)
            %end
            %Var
            Subjects=aSubjects;
            w=1;
            wlimit=10;
            while (length(aSubjects)./length(dSubjects) < 0.75) && (w<=wlimit)
                disp(['bad misalignment selection n=' num2str(length(Subjects)) ' trying again with ' num2str(w) ' missing feature(s)']);
                NumMissingFeatures=NumMissingFeatures+w;
                CheckAlignDataMaskSumMask(CheckAlignDataMaskSum>=((sum(ImportantFeaturesMask)-NumMissingFeatures)/sum(ImportantFeaturesMask)))=1;
                CheckAlignDataMaskSumMaskMean=mean(CheckAlignDataMaskSumMask,1);
                aSubjects=find(CheckAlignDataMaskSumMaskMean>aSubjectThresh);
                Subjects=aSubjects;
                w=w+1;
            end
            if length(aSubjects)./length(dSubjects) < 0.75
                disp(['bad misalignment selection n=' num2str(length(Subjects))]);
                Subjects=dSubjects;
            end

        end
        disp(num2str(Subjects));

        two=1+1;

        fulltraining_in=single(zeros(sum(DilROI.cdata==1)*num_train,num_feat));
        fulltraining_grad=single(zeros(sum(DilROI.cdata==1)*num_train,num_feat));
        fulldesired_train=single(zeros(sum(DilROI.cdata==1)*num_train,1));
        training_in=single(zeros(sum(DilROI.cdata==1)*sum(Subjects<=num_train),num_feat));
        desired_train=single(zeros(sum(DilROI.cdata==1)*sum(Subjects<=num_train),1));
        s=0;
        for j=1:num_train
            fulltraining_in(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=training_data(DilROI.cdata==1,:,j);
            fulltraining_grad(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=training_grad(DilROI.cdata==1,:,j);
            fulldesired_train(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,j);
            if ismember(j,Subjects)
                s=s+1;
                training_in(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=training_data(DilROI.cdata==1,:,j);
                desired_train(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,j);
             end
        end
        disp([num2str(s) 'Training Subjects']);

        fulltest_in=single(zeros(sum(DilROI.cdata==1)*num_test,num_feat));
        fulltest_grad=single(zeros(sum(DilROI.cdata==1)*num_test,num_feat));
        fulldesired_test=single(zeros(sum(DilROI.cdata==1)*num_test,1));
        test_in=single(zeros(sum(DilROI.cdata==1)*sum(Subjects>num_train),num_feat));
        desired_test=single(zeros(sum(DilROI.cdata==1)*sum(Subjects>num_train),1));
        s=0;
        for j=1:num_test
            fulltest_in(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=test_data(DilROI.cdata==1,:,j);
            fulltest_grad(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=test_grad(DilROI.cdata==1,:,j);
            fulldesired_test(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,j+num_train);
            if ismember(j+num_train,Subjects)
                s=s+1;
                test_in(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=test_data(DilROI.cdata==1,:,j);
                desired_test(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,j+num_train);
            end
        end
        disp([num2str(s) 'Test Subjects']);

        desired_test=desired_test';
        training_in=((training_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(training_in),1))./repmat(std_features(AreaFeatureMask),length(training_in),1));
        test_in=((test_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(test_in),1))./repmat(std_features(AreaFeatureMask),length(test_in),1));
        %% MLP Example
        %if FIX == 0 %%%
        %load('HackerQAData.mat'); ###
        %loads data: training_in test_in desired_train desired_test 
        %training_in = grayordinates X features (concat across subjects along grayordinates) 210 Subjects ###
        %desired_train = grayordinates X 1 vector (values=1:N classes integers) ###
        %test_in = grayordinates X features (concat across subjects along grayordinates) 29 subjects ###
        %desired_test = 1 X grayordiantes (values=1:N classes integers) might need to be flipped ###
        %save as .mat file training_in desired_train test_in desired_test


        %ncomp=2500; 
        %weight_ini = 0.01;
        num_hid_nodes = hidden(h);
        num_out_nodes = length(unique(desired_train)); % # of classes
        num_iter=4000;
        if strcmp(Type,'Group')
            if i==1
                stop_point=1000;
                shortlimit=1000;
            elseif i==2 || i==3
                stop_point=-1; %4000
                shortlimit=4000; %proportion of total iterations that must be completed
            end
            %stop_point=-1; %-1 = don't stop (controlled by annealing break logic instead)
        elseif strcmp(Type,'Individual')
            stop_point=-1; %4000
            shortlimit=4000; %proportion of total iterations that must be completed
        end


        %% Learning Rate (n) Vector
        % Generalized logistic curve
        % in log(iterations) time-scale
        vvo=1;QQo=.5;AAo=.4e-4;KKo=2e-4;BBo=3;MMo=0;
        timespace=unique(ceil(logspace(0,log10(4000-1e-8),500)));
        x=linspace(-1,1,length(timespace));
        nvecorig=AAo+(KKo-AAo)./(1+QQo*exp(-BBo*(x-MMo))).^(1/vvo);
        % Summary parameters (inputs) for generation internally
        %nlogistic=[vvo,QQo,AAo,KKo,BBo,MMo];
        % Use nvec as input for precomputed curve
        nvecorig=interp1(timespace,nvecorig,1:4000);            
            

        %% Annealing parameters    %parameter 4 is percent error change, it is a threshold that causes stopping when below
        K=[0 0 0.3 1e-5 .01 .95 1];

        %% Other parameters
        minfun='AUC';
        minfun='SSE';
        minfun='AUCSSE';
        optnet=0;

        %% Run
        c=1;
        if strcmp(Type,'Group')
            if i==1
                n=2;
            else
                n=nprev;
            end
        elseif strcmp(Type,'Individual')
            n=2;           
        end
        
        %    if i==4
        %    n=nprev;
        %elseif i>1
        %    if n > 1
        %        n=nprev-1;
        %    else
        %        n=nprev;
        %    end
        %end
        backup=0;
        toolong=0;
        tooshort=1;
        %if i==1
            AUC=[0 ; 0];
            MSE={[1 1] [1 1]};
            AUCStack(1:10)=0;
            MSEStack(1:10)=1;
            AUCPrev=0;
            MSEPrev=1;
            iter=0;
        %end
        while ((AUC(length(AUC)-1,1) < 0.98) || c==1) && (c<10) && (backup==0) && (((i==1) && (iter<stop_point)) || i>1 || numruns==1)
            nvec=nvecorig/2^(n);
            if c>1
                disp(['AUC=' num2str(AUC(length(AUC)-1,1) < 0.98) ' RMS=' num2str((MSE{1,1}(length(MSE{1,1})-1,2) > 0.1)) ' c=' num2str(c<10) ' toolong=' num2str(toolong==0) ' tooshort=' num2str(tooshort==1) ' n=' num2str(2^(n)) ' backup=' num2str(backup==0)]);
                if (max(AUCStack)==AUCStack(c-1)) || (min(MSEStack)==MSEStack(c-1)) %|| tooshort==1
                    n=n+1;
                    nvec=nvecorig/2^(n);
                elseif ~(max(AUCStack)==AUCStack(c-1)) && ~(min(MSEStack)==MSEStack(c-1)) %&& tooshort==0
                    if numruns > 1 || iter>shortlimit || strcmp(Type,'Individual')
                        backup=1;
                    end
                end
            end
            if backup == 0
                num_iter=4000 + ((n-2) * 2000); %n=2,4=4000; n=3,8=6000; n=4,16=10000; n=5,32=12000; n=6,64=16000
                save_times=unique(ceil(logspace(0,log10(num_iter-1e-8),num_iter/8))); %500        
                if (num_iter > 4000)
                    nvec(4000:num_iter)=(nvec(4000) - nvec(4000-1)) + nvec(4000);
                else
                    nvec=nvec(1:num_iter);
                end
                if (iter<shortlimit)
                    [weights1, out_weights1, train_out, test_out,AUC,MSE,Annealing_Log,iter] = ...
                        MLP_PCA_variable_learning_MSE_differential_annealing_v6(...
                        training_in, test_in, desired_test, desired_train,...
                        weight_ini, num_hid_nodes, num_out_nodes, ...
                        nvec, num_iter,save_times,stop_point,K,minfun,optnet);


                    AUCStack(c)=AUC(length(AUC)-1,1);
                    MSEStack(c)=MSE{1,1}(length(MSE{1,1})-1,2);
                    %if (iter == num_iter) && ((max(AUCStack)==AUCStack(c)) || (min(MSEStack)==MSEStack(c)))
                    %    toolong=1;
                    %end
                    if (iter>=shortlimit) || (AUC(length(AUC)-1,1) > 0.98)
                        tooshort=0;
                    end
                    if (AUC(length(AUC)-1,1) < 0.95) && (iter ~= num_iter) && (stop_point == -1)
                        tooshort=1;
                    end
                    AllStack{c}.weights1=weights1;
                    AllStack{c}.out_weights1=out_weights1;
                    AllStack{c}.AUC=AUC;
                    AllStack{c}.MSE=MSE;
                    AllStack{c}.Annealing_Log=Annealing_Log;
                else
                    backup=1;
                    break
                end
            else
                disp('BackingUp');
                weights1=AllStack{c-2}.weights1;
                out_weights1=AllStack{c-2}.out_weights1;
                AUC=AllStack{c-2}.AUC;
                MSE=AllStack{c-2}.MSE;
                Annealing_Log=AllStack{c-2}.Annealing_Log;
                n=n-1;
            end
            c=c+1;
        end
        if backup == 0
            disp(['AUC=' num2str(AUC(length(AUC)-1,1) < 0.98) ' RMS=' num2str((MSE{1,1}(length(MSE{1,1})-1,2) > 0.1)) ' c=' num2str(c<10) ' toolong=' num2str(toolong==0) ' tooshort=' num2str(tooshort==1) ' n=' num2str(2^(n)) ' backup=' num2str(backup==0)]);
        end

        if i>1
            if ((AUCOne<max(AUCStack)) && (MSEOne>min(MSEStack))) || i==3
                disp(['Stopping on i=' num2str(i)]);
                stop=1;
            end
        end

        if i==1
            AUCOne=AUC(length(AUC)-1,1);
            MSEOne=MSE{1,1}(length(MSE{1,1})-1,2);
            stop=0;
        end
        nprev=n;

        %else %%%
        %    load([OutputClassifier '/' num2str(area) '_' AreaName '_' num2str(hidden(h)) '.mat']); %%%
        %end %%%
    %% Output Classes
        %train_output=train_out(:,:,length(AUC));
        %test_output=test_out(:,:,length(AUC));
        fulltraining_in=((fulltraining_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(fulltraining_in),1))./repmat(std_features(AreaFeatureMask),length(fulltraining_in),1));
        fulltest_in=((fulltest_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(fulltest_in),1))./repmat(std_features(AreaFeatureMask),length(fulltest_in),1));       
        a = 1;
        b = 1/10;

        input = [ones(size(fulltraining_in,1),1) , fulltraining_in]; %append a bias term to all inputs
        V1 = input*weights1; %(147 x num_hid_nodes matrix): each row is a double trial, each column represents the V(j)
        y = a*tanh(b*V1); %y values for hidden layer
        y(:,1) = 1; %apply bias term
        V3 = y*out_weights1; %(147 x num_out_nodes matrix): each row is a double trial, each column represents the V(j)
        output = 1./(1 + exp(-a*V3));
        train_output=output;

        input = [ones(size(fulltest_in,1),1) , fulltest_in]; %append a bias term to all inputs
        V1 = input*weights1; %(147 x num_hid_nodes matrix): each row is a double trial, each column represents the V(j)
        y = a*tanh(b*V1); %y values for hidden layer
        y(:,1) = 1; %apply bias term
        V3 = y*out_weights1; %(147 x num_out_nodes matrix): each row is a double trial, each column represents the V(j)
        output = 1./(1 + exp(-a*V3));
        test_output=output;

        OutTrain=DilROI;
        OutTest=DilROI;
        OutTrain.cdata=single(zeros(num_GO,num_train));
        for j=1:num_train
            OutTrain.cdata(DilROI.cdata==1,j)=train_output(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),1);
        end
        OutTest.cdata=single(zeros(num_GO,num_test));
        for j=1:num_test
            OutTest.cdata(DilROI.cdata==1,j)=test_output(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),1);
        end

        fulltraining_grad=(fulltraining_grad(:,AreaFeatureMask)./repmat(std_features(AreaFeatureMask),length(fulltraining_grad),1));
        fulltest_grad=(fulltest_grad(:,AreaFeatureMask)./repmat(std_features(AreaFeatureMask),length(fulltest_grad),1));

        %find derivative at an input with respect to each 
        input = [ones(size(fulltraining_in,1),1) , fulltraining_in]; %prepend a bias term to all inputs
        V1 = input*weights1;
        y = a*tanh(b*V1);
        %y = Space X 8
        dydi = a * b * sech(b * V1).^2;%for input neurons
        dydx = repmat(dydi,1,1,size(input, 2)) .* permute(repmat(weights1, 1, 1, size(input, 1)), [3, 2, 1]);%for actual inputs
        %dydx = Space X 8 X Features
        y(:,1) = 1; %apply bias term
        V3 = y*out_weights1;
        %output = 1./(1 + exp(-a*V3));
        %output = Space X Classes
        doutdV3 = a * exp(a * V3) ./ (exp(a * V3) + 1).^2;
        doutdy = repmat(doutdV3,1,1,size(out_weights1, 1)) .* permute(repmat(out_weights1, 1, 1, size(input, 1)), [3, 2, 1]);
        %doutdy = Space X Classes X 8
        doutdx = zeros(size(doutdy, 1), size(doutdy, 2), size(input, 2));
        for j = 1:size(doutdy, 1)
            doutdx(j, :, :) = reshape(doutdy(j, :, :), size(doutdy, 2), size(doutdy, 3)) * reshape(dydx(j, :, :), size(dydx, 2), size(dydx, 3));
        end
        %doutdx = Space X Classes X Features
        output=reshape(squeeze(doutdx(:, 1, 2:end)),sum(DilROI.cdata==1),num_train,sum(AreaFeatureMask));
        gradoutput=reshape(fulltraining_grad,sum(DilROI.cdata==1),num_train,sum(AreaFeatureMask));
        gradoutput=gradoutput.*output;
        outputMax=squeeze(max(output,[],1));
        outputMin=squeeze(min(output,[],1));
        outputLogicalMax=abs(outputMax)>abs(outputMin);
        outputLogicalMin=abs(outputMax)<abs(outputMin);
        outputExtrema=outputMax;
        outputExtrema(outputLogicalMin)=outputMin(outputLogicalMin);
        outputMean=mean(outputExtrema,1);

        gradoutputMax=squeeze(max(gradoutput,[],1));
        gradoutputMin=squeeze(min(gradoutput,[],1));
        outputLogicalMax=abs(gradoutputMax)>abs(gradoutputMin);
        gradoutputLogicalMin=abs(gradoutputMax)<abs(gradoutputMin);
        gradoutputExtrema=gradoutputMax;
        gradoutputExtrema(gradoutputLogicalMin)=gradoutputMin(gradoutputLogicalMin);
        outputMeanGrad=mean(gradoutputExtrema,1);
        
        outputMaps=squeeze(mean(output,2));
        outputgradMaps=squeeze(mean(gradoutput,2));
        OutFeaturesRaw=BorderROI;
        OutFeatures=BorderROI;
        OutFeaturesROI=BorderROI;
        OutFeaturesGrad=BorderROI;
        for j=1:sum(AreaFeatureMask)
            OutFeaturesRaw.cdata(BorderROI.cdata==1,j)=outputMaps(DilROIBorderROI==1,j);
            OutFeatures.cdata(BorderROI.cdata==1,j)=outputMaps(DilROIBorderROI==1,j).*repmat(real_std_features(j),sum(BorderROI.cdata==1),1);
            OutFeaturesROI.cdata(BorderROI.cdata==1,j)=outputMaps(DilROIBorderROI==1,j).*repmat(roi_std_features(j),sum(BorderROI.cdata==1),1);
            OutFeaturesGrad.cdata(BorderROI.cdata==1,j)=outputgradMaps(DilROIBorderROI==1,j);
        end

        Weights=mean(abs(OutFeaturesGrad.cdata(BorderROI.cdata==1,:)));
        %OutFeatures.cdata=single(zeros(num_GO,sum(AreaFeatureMask)));
        %OutFeatures.cdata(DilROI.cdata==1,:)=outputMaps;

        %Quality=[sum(OutTrain.cdata(ROI.cdata==1,:)) sum(OutTest.cdata(ROI.cdata==1,:))];
        %Thresh=prctile(Quality,25);
        %Subjects=find(Quality>Thresh);
        %end
        %% Save
        %save([OutputClassifier '/' num2str(i) '_' AreaName '_' num2str(hidden(h)) '.mat'],'training_in','desired_train','test_in','desired_test','weights1','out_weights1','train_out','test_out','AUC','MSE','Annealing_Log','weight_ini','num_hid_nodes','num_out_nodes','nvec','num_iter','save_times','stop_point','K','minfun','optnet')
        %save([OutputClassifier '/' num2str(i) '_' AreaName '_' num2str(hidden(h)) '.mat'],'training_in','desired_train','test_in','desired_test','weight_ini','num_hid_nodes','num_out_nodes','nvec','num_iter','save_times','stop_point','K','minfun','optnet')
        save([OutputClassifier '/' num2str(area) '_' AreaName '_' num2str(hidden(h)) '.mat'],'ROI','DilROI','outputMean','outputMeanGrad','weights1','out_weights1','AUC','MSE','Annealing_Log','weight_ini','num_hid_nodes','num_out_nodes','nvec','num_iter','save_times','stop_point','K','minfun','optnet','Weights')

        %if FIX ==0 %%%
        ciftisavereset(OutTrain,[OutputClassifier '/' num2str(area) '_' AreaName '_train_area_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_train_area_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_train_area_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputTrainNames]);
        ciftisavereset(OutTest,[OutputClassifier '/' num2str(area) '_' AreaName '_test_area_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_test_area_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_test_area_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputTestNames]);

        ciftisavereset(OutFeaturesRaw,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesRaw_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesRaw_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesRaw_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        ciftisavereset(OutFeatures,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivatives_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivatives_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivatives_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        ciftisavereset(OutFeaturesROI,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesROI_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesROI_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesROI_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        ciftisavereset(OutFeaturesGrad,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesGrad_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesGrad_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesGrad_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        disp(['area=' num2str(area)]);
        disp([AreaName]);
        disp(['h=' num2str(hidden(h))]);
        disp('Finished');

        if stop == 1
            break
        end
        %end %%%
        %two=1+1;
        %AllAUC(h,i)=AUC(end,1);
        %AllMSETrain(h,i)=MSE{1,1}(end,1);
        %AllMSETest(h,i)=MSE{1,1}(end,2);
        %save([OutputClassifier '/Performance.mat'],'AllAUC','AllMSETrain','AllMSETest');
    end
end

end

