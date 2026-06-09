function [AllAUC AllMSETrain, AllMSETest] = TrainMLPClassifierOld(InputTrainDense,InputTestDense,InputTrainParcellated,InputTestParcellated,InputTrainDistortion,InputTestDistortion,InputParcellation,InputAdjacencyMatrix,InputAdjacencyReordering,InputWeights,Surface,SurfaceROI,GroupArealFingerPrints,wbcommand,OutputClassifier,area,AreaName,InputTrainNames,InputTestNames,InputFeatureNames)

%load([OutputClassifier '/Performance.mat']);
start=1;
%start=50;
Distance=20;
%OutlierSubjectPercentile=10;
dSubjectThresh=2;
num_task_maps=20;

SurfaceROI=gifti(SurfaceROI);
SurfaceROI=sum(SurfaceROI.cdata);

InputParcellation = ciftiopen(InputParcellation,wbcommand);
InputAdjacencyMatrix = ciftiopen(InputAdjacencyMatrix,wbcommand);

InputAdjacencyReordering = load(InputAdjacencyReordering);

invInputAdjacencyReordering=InputAdjacencyReordering*0;
for i=1:length(InputAdjacencyReordering);
    ii=InputAdjacencyReordering(i);
    invInputAdjacencyReordering(ii)=i;
end

invInputAdjacencyMatrix=InputAdjacencyMatrix;
invInputAdjacencyMatrix.cdata=InputAdjacencyMatrix.cdata(invInputAdjacencyReordering,invInputAdjacencyReordering);

fid = fopen(InputWeights);
SpreadSheetD=textscan(fid,'%s','delimiter',',');
FeatureMask=[0 0 0 1 2 0 0 0 0 0 0 0 0 0 0 0 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4];
SpreadSheetD = reshape(SpreadSheetD{1,1},length(FeatureMask),length(SpreadSheetD{1,1})/length(FeatureMask))';
for i=1:size(SpreadSheetD,1)
    for j=1:size(SpreadSheetD,2)
        SpreadSheetDnum{i,j}=str2num(SpreadSheetD{i,j});
    end
end
SpreadSheetDcrop=cell2mat((SpreadSheetDnum(2:end,FeatureMask>0)));

n=0;
for i=1:size(InputAdjacencyMatrix.cdata,1)
    BorderAreas=find(InputAdjacencyMatrix.cdata(i,:)>0);
    Dcells{i}=SpreadSheetDcrop(n+1:n+length(BorderAreas),:);
    BorderAreasReordered = BorderAreas;%for allocation only
    for b=1:length(BorderAreas)
        BorderAreasReordered(b) = InputAdjacencyReordering(BorderAreas(b));
    end
    [B,I]=sort(BorderAreasReordered);
    Dcells{i}=Dcells{i}(I,:);
    n=n+length(BorderAreas);
end

numAreas=max(InputParcellation.cdata);

for i=1:numAreas
    newDcells{1,i}=Dcells{invInputAdjacencyReordering(i)};
end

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

GroupArealFingerPrints=ciftiopen(GroupArealFingerPrints,wbcommand);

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
%fid = fopen(InputTrainParcellated);
%txtfileArray = textscan(fid,'%s');
%txtfileArray = txtfileArray{1,1};
%pscalarName = txtfileArray{1,1}
%pscalar = ciftiopen([pscalarName],wbcommand);
%training_fingerprints=single(zeros(size(pscalar.cdata,1),size(pscalar.cdata,2),length(txtfileArray)));
%for i=1:length(txtfileArray)
%    pscalarName = txtfileArray{i,1}
%    pscalar = ciftiopen([pscalarName],wbcommand);
%    training_fingerprints(:,:,i)=pscalar.cdata;
%end
%clear txtfileArray;
%fid = fopen(InputTestParcellated);
%txtfileArray = textscan(fid,'%s');
%txtfileArray = txtfileArray{1,1};
%pscalarName = txtfileArray{1,1}
%pscalar = ciftiopen([pscalarName],wbcommand);
%test_fingerprints=single(zeros(size(pscalar.cdata,1),size(pscalar.cdata,2),length(txtfileArray)));
%for i=1:length(txtfileArray)
%    pscalarName = txtfileArray{i,1}
%    pscalar = ciftiopen([pscalarName],wbcommand);
%    test_fingerprints(:,:,i)=pscalar.cdata;
%end

FeatureMask=FeatureMask(FeatureMask>0);
%ModalityWeightsGen(FeatureMask==1)=sum(FeatureMask==1);
%ModalityWeightsGen(FeatureMask==2)=sum(FeatureMask==2);
%ModalityWeightsGen(FeatureMask==3)=sum(FeatureMask==3);
%ModalityWeightsGen(FeatureMask==4)=sum(FeatureMask==4);   
%ModalityWeightsGen=1./(ModalityWeightsGen./length(FeatureMask));

%numOther=sum(FeatureMask==1)+sum(FeatureMask==2)+sum(FeatureMask==3);

%create classifier ROI and desired labels
hidden=round(logspace(log10(2),log10(200),30));
hidden=[4 5 6 7 8 9 10 11 12 13 14 15]; %9
hidden=8;
for i=area %start:numAreas %12
    disp('Start');
    disp(['i=' num2str(i)]);
    disp([AreaName]);
for h=1:length(hidden)
    disp(['h=' num2str(h)]);
    ROI=InputParcellation;
    ROI.cdata=InputParcellation.cdata * 0;   
    ROI.cdata(InputParcellation.cdata==i,:)=1;
    ciftisavereset(ROI,[OutputClassifier '/' num2str(i) '.dscalar.nii'],wbcommand);
    unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(i) '.dscalar.nii COLUMN ' num2str(Distance) ' ' num2str(Distance) ' ' OutputClassifier '/' num2str(i) '.dscalar.nii -' hemisphereword '-surface ' Surface ' -nearest']);
    DilROI=ciftiopen([OutputClassifier '/' num2str(i) '.dscalar.nii'],wbcommand);
    unix(['rm ' OutputClassifier '/' num2str(i) '.dscalar.nii']);
    Classes=(ROI.cdata-2)*-1;
    
    data=cat(3,training_data,test_data);
    mean_data=mean(data,3);
    mean_features=mean(mean_data,1);
    std_features=squeeze(mean(std(data,[],1),3));
    FeatureCategories=[repmat(1,1,1) repmat(2,1,1) repmat(3,1,num_task_maps) repmat(4,1,num_feat-(1+1+num_task_maps+3+8)) repmat(5,1,3) repmat(6,1,8)];
    std_featuresCatMedian=[repmat(median(std_features(FeatureCategories==1)),1,1) repmat(median(std_features(FeatureCategories==2)),1,1) repmat(median(std_features(FeatureCategories==3)),1,num_task_maps) repmat(median(std_features(FeatureCategories==4)),1,num_feat-(1+1+num_task_maps+3+8)) repmat(median(std_features(FeatureCategories==5)),1,3) repmat(median(std_features(FeatureCategories==6)),1,8)];
    std_features=std_featuresCatMedian;
    
    %normdata=((data(:,:,:)-repmat(mean_features,length(data),1,num_train+num_test))./repmat(std_features,length(data),1,num_train+num_test));
    
    %%AreaFeatureMask=setdiff(1:1:num_feat,[numOther+i numOther+numAreas+i]);
    if area ~=1
        AreaFeatureMask=[1:1:num_feat];
    else
        AreaFeatureMask=[1:1:num_feat-11];
    end
    two=1+1;
    %for j=1:num_train
        %individualplane(:,j)=((mean(training_data(ROI.cdata==1,:,j))-mean_features)./std_features)';
        %individualcube(:,:,j)=((training_data(ROI.cdata==1,:,j)-repmat(mean_features,sum(ROI.cdata==1),1,1))./repmat(std_features,sum(ROI.cdata==1),1,1));
    %end
    %for j=1:num_test
        %individualplane(:,j+num_train)=((mean(test_data(ROI.cdata==1,:,j))-mean_features)./std_features)';
        %individualcube(:,:,j+num_train)=((test_data(ROI.cdata==1,:,j)-repmat(mean_features,sum(ROI.cdata==1),1,1))./repmat(std_features,sum(ROI.cdata==1),1,1));
    %end

    individualdistortionplane=2.^abs([training_distortion test_distortion]);
    d=mean(individualdistortionplane(ROI.cdata==1,:),1);
    
    %InArea=mean(((data(ROI.cdata==1,:,:)-repmat(mean_features,sum(ROI.cdata==1),1,num_train+num_test))./repmat(std_features,sum(ROI.cdata==1),1,num_train+num_test)),1);
    %Surround=mean(((data((DilROI.cdata-ROI.cdata)==1,:,:)-repmat(mean_features,sum((DilROI.cdata-ROI.cdata)==1),1,num_train+num_test))./repmat(std_features,sum((DilROI.cdata-ROI.cdata)==1),1,num_train+num_test)),1);
    %Diff=squeeze(abs(mean(InArea,3)-mean(Surround,3)))';%.*[repmat((1/2),1,2) repmat((1/86),1,86) repmat((0),1,150) repmat((1/11),1,11)];
    %Diff(Diff<1)=0;
    %Diff=Diff.*[repmat((1/2),1,2) repmat((1/86),1,86) repmat((0),1,150) repmat((1/11),1,11)];
    %SubDiff=squeeze(abs(mean(squeeze(InArea).*repmat(Diff,1,num_train+num_test),1)-mean(squeeze(Surround).*repmat(Diff,1,num_train+num_test),1)));
    %SubDiff=((SubDiff)./sum(SubDiff)).*length(SubDiff);
    %r=SubDiff;
    %SubWeights=((SubDiff./d)./sum(SubDiff./d)).*length(SubDiff./d);
    %ssd=squeeze(mean(mean(sqrt(sum(repmat(Diff,sum(ROI.cdata==1),1,num_train+num_test).*(((data(ROI.cdata==1,:,:)-repmat(mean_features,sum(ROI.cdata==1),1,num_train+num_test))./repmat(std_features,sum(ROI.cdata==1),1,num_train+num_test))-repmat(mean(repmat(reshape(SubWeights,1,1,length(SubWeights)),sum(ROI.cdata==1),length(AreaFeatureMask),1).*((data(ROI.cdata==1,:,:)-repmat(mean_features,sum(ROI.cdata==1),1,num_train+num_test))./repmat(std_features,sum(ROI.cdata==1),1,num_train+num_test)),3),1,1,num_train+num_test)).^2)),1),2))';
    
    %%groupvector=GroupArealFingerPrints.cdata(i,:)';
    %individualplane=[squeeze(training_fingerprints(i,:,:)) squeeze(test_fingerprints(i,:,:))];
    
    %w=(mean(abs(newDcells{1,i})).*ModalityWeightsGen)';
    %%w=mean(abs(newDcells{1,i}));
    
    %%R = weightedcorrs([groupvector(AreaFeatureMask) individualplane(AreaFeatureMask,:)], w(AreaFeatureMask));
    %R = weightedcorrs([mean(individualplane(AreaFeatureMask,:),2) individualplane(AreaFeatureMask,:)], w(AreaFeatureMask));
    
    %rw=R(1,2:end);
    %%r = paircorr_mod(groupvector(AreaFeatureMask),individualplane(AreaFeatureMask,:));
    %r = paircorr_mod(mean(individualplane(AreaFeatureMask,:),2),individualplane(AreaFeatureMask,:));
    %r = paircorr_mod(mean(reshape(individualcube(:,AreaFeatureMask,:),size(individualcube(:,AreaFeatureMask,:),1)*size(individualcube(:,AreaFeatureMask,:),2),size(individualcube(:,AreaFeatureMask,:),3)),2),reshape(individualcube(:,AreaFeatureMask,:),size(individualcube(:,AreaFeatureMask,:),1)*size(individualcube(:,AreaFeatureMask,:),2),size(individualcube(:,AreaFeatureMask,:),3)));

    %rSubjectThresh=prctile(r,OutlierSubjectPercentile);
    %Subjects=find(r>rSubjectThresh || d<dSubjectThresh);   Broken
    dSubjects=find(d<dSubjectThresh);
    %R = r(dSubjects);
    %rSubjectThresh=prctile(R,10);
    %rSubjects=find(R>rSubjectThresh);
    %Subjects=dSubjects(rSubjects);
    Subjects=dSubjects;
    %Subjects=[1:1:length(d)];
    %for I=1:2
    %I
    disp(num2str(Subjects));
    
    two=1+1;

    fulltraining_in=single(zeros(sum(DilROI.cdata==1)*num_train,num_feat));
    fulldesired_train=single(zeros(sum(DilROI.cdata==1)*num_train,1));
    training_in=single(zeros(sum(DilROI.cdata==1)*sum(Subjects<=num_train),num_feat));
    desired_train=single(zeros(sum(DilROI.cdata==1)*sum(Subjects<=num_train),1));
    s=0;
    for j=1:num_train
        fulltraining_in(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=training_data(DilROI.cdata==1,:,j);
        fulldesired_train(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,:);
        if ismember(j,Subjects)
            s=s+1;
            training_in(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=training_data(DilROI.cdata==1,:,j);
            desired_train(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,:);
         end
    end
    disp([num2str(s) 'Training Subjects']);

    fulltest_in=single(zeros(sum(DilROI.cdata==1)*num_test,num_feat));
    fulldesired_test=single(zeros(sum(DilROI.cdata==1)*num_test,1));
    test_in=single(zeros(sum(DilROI.cdata==1)*sum(Subjects>num_train),num_feat));
    desired_test=single(zeros(sum(DilROI.cdata==1)*sum(Subjects>num_train),1));
    s=0;
    for j=1:num_test
        fulltest_in(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=test_data(DilROI.cdata==1,:,j);
        fulldesired_test(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,:);
        if ismember(j+num_train,Subjects)
            s=s+1;
            test_in(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=test_data(DilROI.cdata==1,:,j);
            desired_test(1+((s-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((s-1)*sum(DilROI.cdata==1)),:)=Classes(DilROI.cdata==1,:);
        end
    end
    disp([num2str(s) 'Test Subjects']);

    desired_test=desired_test';
    training_in=((training_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(training_in),1))./repmat(std_features(AreaFeatureMask),length(training_in),1));
    test_in=((test_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(test_in),1))./repmat(std_features(AreaFeatureMask),length(test_in),1));
%% MLP Example
%load('HackerQAData.mat'); ###
%loads data: training_in test_in desired_train desired_test 
%training_in = grayordinates X features (concat across subjects along grayordinates) 210 Subjects ###
%desired_train = grayordinates X 1 vector (values=1:N classes integers) ###
%test_in = grayordinates X features (concat across subjects along grayordinates) 29 subjects ###
%desired_test = 1 X grayordiantes (values=1:N classes integers) might need to be flipped ###
%save as .mat file training_in desired_train test_in desired_test


%ncomp=2500; 
weight_ini = 0.01;
num_hid_nodes = hidden(h);
num_out_nodes = length(unique(desired_train)); % # of classes
num_iter=4000; %4000
save_times=unique(ceil(logspace(0,log10(num_iter-1e-8),num_iter/8))); %500
stop_point=-1; %-1 = don't stop (controlled by annealing break logic instead)

%% Learning Rate (n) Vector
% Generalized logistic curve
% in log(iterations) time-scale
vvo=1;QQo=.5;AAo=.4e-4;KKo=2e-4;BBo=3;MMo=0;
x=linspace(-1,1,length(save_times));
nvec=AAo+(KKo-AAo)./(1+QQo*exp(-BBo*(x-MMo))).^(1/vvo);

% Summary parameters (inputs) for generation internally
%nlogistic=[vvo,QQo,AAo,KKo,BBo,MMo];

% Use nvec as input for precomputed curve
nvec=interp1(save_times,nvec,1:num_iter);

%% Annealing parameters    %parameter 4 is percent error change, it is a threshold that causes stopping when below
K=[0 0 0.3 1e-5 .01 .95 1];

%% Other parameters
minfun='AUC';
minfun='SSE';
minfun='AUCSSE';
optnet=0;

%% Run
nvecorig=nvec;
AUCStack(1:10)=0;
MSEStack(1:10)=1;
c=1;
n=0;
backup=0;
toolong=0;
tooshort=1;
AUC=[0 ; 0];
MSE={[1 1] [1 1]};
while (((AUC(length(AUC)-1,1) < 0.99) && (MSE{1,1}(length(MSE{1,1})-1,2) > 0.2)) || (tooshort==1)) && (c<10) && (toolong==0) && (backup==0)
    if c>1
        disp(['AUC=' num2str(AUC(length(AUC)-1,1) < 0.99) ' RMS=' num2str((MSE{1,1}(length(MSE{1,1})-1,2) > 0.2)) ' c=' num2str(c<10) ' toolong=' num2str(toolong==0) ' tooshort=' num2str(tooshort==1) ' n=' num2str(2^(n)) ' backup=' num2str(backup==0)]);
        if ((max(AUCStack)==AUCStack(c-1)) || (min(MSEStack)==MSEStack(c-1))) || tooshort==1
            n=n+1;
            nvec=nvecorig/2^(n);
        elseif ~((max(AUCStack)==AUCStack(c-1)) && ~(min(MSEStack)==MSEStack(c-1)))
            if n>0
                n=n-1;
                backup=1;                
            end
            nvec=nvecorig/2^(n);
        else
            two=1+1;
        end
    end
    if backup == 0
[weights1, out_weights1, train_out, test_out,AUC,MSE,Annealing_Log] = ...
    MLP_PCA_variable_learning_MSE_differential_annealing_v6(...
        training_in, test_in, desired_test, desired_train,... 
        weight_ini, num_hid_nodes, num_out_nodes, ...
        nvec, num_iter,save_times,stop_point,K,minfun,optnet);
    AUCStack(c)=AUC(length(AUC)-1,1);
    MSEStack(c)=MSE{1,1}(length(MSE{1,1})-1,2);
    if (length(AUC)==length(save_times)) && ((max(AUCStack)==AUCStack(c)) || (min(MSEStack)==MSEStack(c)))
        toolong=1;
    end
    if length(AUC)./length(save_times)>0.4
        tooshort=0;
    end
    if (AUC(length(AUC)-1,1) < 0.8) && (length(AUC) ~= length(save_times))
        tooshort=1;
    end
    AllStack{c}.weights1=weights1;
    AllStack{c}.out_weights1=out_weights1;
    AllStack{c}.AUC=AUC;
    AllStack{c}.MSE=MSE;
    AllStack{c}.Annealing_Log=Annealing_Log;
    else
        disp('BackingUp');
    weights1=AllStack{c-2}.weights1;
    out_weights1=AllStack{c-2}.out_weights1;
    AUC=AllStack{c-2}.AUC;
    MSE=AllStack{c-2}.MSE;
    Annealing_Log=AllStack{c-2}.Annealing_Log;
    end
    c=c+1;
end
if backup == 0
    disp(['AUC=' num2str(AUC(length(AUC)-1,1) < 0.99) ' RMS=' num2str((MSE{1,1}(length(MSE{1,1})-1,2) > 0.2)) ' c=' num2str(c<10) ' toolong=' num2str(toolong==0) ' tooshort=' num2str(tooshort==1) ' n=' num2str(2^(n)) ' backup=' num2str(backup==0)]);
end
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
    output=reshape(squeeze(doutdx(:, 1, 2:end)),sum(DilROI.cdata==1),num_train,length(AreaFeatureMask));
    outputMax=squeeze(max(output,[],1));
    outputMin=squeeze(min(output,[],1));
    outputLogicalMax=abs(outputMax)>abs(outputMin);
    outputLogicalMin=abs(outputMax)<abs(outputMin);
    outputExtrema=outputMax;
    outputExtrema(outputLogicalMin)=outputMin(outputLogicalMin);
    outputMean=mean(outputExtrema,1);
    
    outputMaps=squeeze(mean(output,2));
    OutFeatures=DilROI;
    for j=1:length(AreaFeatureMask)
        OutFeatures.cdata(DilROI.cdata==1,j)=outputMaps(:,j);
    end
    
    %OutFeatures.cdata=single(zeros(num_GO,length(AreaFeatureMask)));
    %OutFeatures.cdata(DilROI.cdata==1,:)=outputMaps;
    
    %Quality=[sum(OutTrain.cdata(ROI.cdata==1,:)) sum(OutTest.cdata(ROI.cdata==1,:))];
    %Thresh=prctile(Quality,25);
    %Subjects=find(Quality>Thresh);
    %end
    %% Save
    %save([OutputClassifier '/' num2str(i) '_' AreaName '_' num2str(h) '.mat'],'training_in','desired_train','test_in','desired_test','weights1','out_weights1','train_out','test_out','AUC','MSE','Annealing_Log','weight_ini','num_hid_nodes','num_out_nodes','nvec','num_iter','save_times','stop_point','K','minfun','optnet')
    %save([OutputClassifier '/' num2str(i) '_' AreaName '_' num2str(h) '.mat'],'training_in','desired_train','test_in','desired_test','weight_ini','num_hid_nodes','num_out_nodes','nvec','num_iter','save_times','stop_point','K','minfun','optnet')
    save([OutputClassifier '/' num2str(i) '_' AreaName '_' num2str(h) '.mat'],'ROI','DilROI','outputMean','weights1','out_weights1','AUC','MSE','Annealing_Log','weight_ini','num_hid_nodes','num_out_nodes','nvec','num_iter','save_times','stop_point','K','minfun','optnet')

    ciftisavereset(OutTrain,[OutputClassifier '/' num2str(i) '_' AreaName '_train_area_' num2str(h) '.dscalar.nii'],wbcommand);
    unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(i) '_' AreaName '_train_area_' num2str(h) '.dscalar.nii ROW ' OutputClassifier '/' num2str(i) '_' AreaName '_train_area_' num2str(h) '.dscalar.nii -name-file ' InputTrainNames]);
    ciftisavereset(OutTest,[OutputClassifier '/' num2str(i) '_' AreaName '_test_area_' num2str(h) '.dscalar.nii'],wbcommand);
    unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(i) '_' AreaName '_test_area_' num2str(h) '.dscalar.nii ROW ' OutputClassifier '/' num2str(i) '_' AreaName '_test_area_' num2str(h) '.dscalar.nii -name-file ' InputTestNames]);

    ciftisavereset(OutFeatures,[OutputClassifier '/' num2str(i) '_' AreaName '_features_' num2str(h) '.dscalar.nii'],wbcommand);
    unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(i) '_' AreaName '_features_' num2str(h) '.dscalar.nii ROW ' OutputClassifier '/' num2str(i) '_' AreaName '_features_' num2str(h) '.dscalar.nii -name-file ' InputFeatureNames]);

    disp(['i=' num2str(i)]);
    disp([AreaName]);
    disp(['h=' num2str(h)]);
    disp('Finished');

    %two=1+1;
    %AllAUC(h,i)=AUC(end,1);
    %AllMSETrain(h,i)=MSE{1,1}(end,1);
    %AllMSETest(h,i)=MSE{1,1}(end,2);
    %save([OutputClassifier '/Performance.mat'],'AllAUC','AllMSETrain','AllMSETest');
end
end
    two=1+1;

end

