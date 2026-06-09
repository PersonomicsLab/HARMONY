function [ output_args ] = LinearProjectionOfParcellationToIndividuals(IndividualDenseFeatures,GroupArealFingerPrints,InputParcellation,InputAdjacencyMatrix,InputAdjacencyReordering,InputWeights,Surface,wbcommand,OutputWeightsName)

AreaFWHM=10;
RegularizerFWHM=4;

IndividualDenseFeatures = ciftiopen(IndividualDenseFeatures,wbcommand);
GroupArealFingerPrints = ciftiopen(GroupArealFingerPrints,wbcommand);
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


OutputWeights=IndividualDenseFeatures;
OutputWeights.cdata=single(zeros(size(OutputWeights.cdata,1),numAreas));

if ~isempty(strfind(Surface,'.L.'))
    hemisphereword='left';
elseif ~isempty(strfind(Surface,'.R.'))
    hemisphereword='right';
end

AreaSigma = AreaFWHM/(2*(sqrt(2*log(2))));
RegularizerSigma = RegularizerFWHM/(2*(sqrt(2*log(2))));

two=1+1;

FeatureMask=FeatureMask(FeatureMask>0);
ModalityWeightsGen(FeatureMask==1)=sum(FeatureMask==1);
ModalityWeightsGen(FeatureMask==2)=sum(FeatureMask==2);
ModalityWeightsGen(FeatureMask==3)=sum(FeatureMask==3);
ModalityWeightsGen(FeatureMask==4)=sum(FeatureMask==4);   
ModalityWeightsGen=1./(ModalityWeightsGen./length(FeatureMask));

n=1;
for i=1:numAreas
    ROI=InputParcellation;
    ROI.cdata=InputParcellation.cdata * 0;   
    ROI.cdata(InputParcellation.cdata==i,:)=1;
    ciftisavereset(ROI,[OutputWeightsName '_' num2str(i) '.dscalar.nii'],wbcommand);
    unix([wbcommand ' -cifti-smoothing ' OutputWeightsName '_' num2str(i) '.dscalar.nii ' num2str(AreaSigma) ' ' num2str(AreaSigma) ' COLUMN ' OutputWeightsName '_' num2str(i) '.dscalar.nii -' hemisphereword '-surface ' Surface]);
    ROI=ciftiopen([OutputWeightsName '_' num2str(i) '.dscalar.nii'],wbcommand);
    ROI.cdata = ROI.cdata ./ max(ROI.cdata);
    unix(['rm ' OutputWeightsName '_' num2str(i) '.dscalar.nii']);
    BorderAreas=find(invInputAdjacencyMatrix.cdata(i,:)>0);
    %FeatureWeights=abs(newDcells{1,i});
    %MeanWeights=mean(FeatureWeights);
    %FeatureWeights=[MeanWeights ; FeatureWeights];
    AreaFeatureWeights=repmat(sqrt(mean(abs(newDcells{1,i}))),length(BorderAreas)+1,1);
    AreaModalityWeights=repmat(sqrt(ModalityWeightsGen),length(BorderAreas)+1,1);
    DenseFeatureWeights=repmat(sqrt(mean(abs(newDcells{1,i}))),length(IndividualDenseFeatures.cdata),1);
    DenseModalityWeights=repmat(sqrt(ModalityWeightsGen),length(IndividualDenseFeatures.cdata),1);
    %Xprime=demean((GroupArealFingerPrints.cdata([i BorderAreas],:).*AreaFeatureWeights.*AreaModalityWeights));
    %yprime=(IndividualDenseFeatures.cdata.*DenseFeatureWeights.*DenseModalityWeights)';
    %var=((inv(Xprime*Xprime')*Xprime'*yprime).*repmat(ROI.cdata,1,length([i BorderAreas])))';
    var=((pinv(demean((GroupArealFingerPrints.cdata([i BorderAreas],:).*AreaFeatureWeights.*AreaModalityWeights)')) * demean((IndividualDenseFeatures.cdata.*DenseFeatureWeights.*DenseModalityWeights)'))'.*repmat(ROI.cdata,1,length([i BorderAreas])));
    %var=((pinv(demean(GroupArealFingerPrints.cdata([i BorderAreas],:)')) * demean(IndividualDenseFeatures.cdata'))'.*repmat(ROI.cdata,1,length([i BorderAreas])));
    %if sum(var(:,1))>0
        OutputWeights.cdata(:,n)=var(:,1);
    %elseif sum(var(:,1))<0
        %OutputWeights.cdata(:,n)=var(:,1)*-1;
    %end
    %if i==24
        %test=OutputWeights;
        %test.cdata=var;
        %ciftisavereset(test,[OutputWeightsName '_test.dscalar.nii'],wbcommand);
        %OutputWeights.cdata(:,n)=var(:,1);
    %end

    %OutputWeights.cdata=var;
    n=n+1;
end


ciftisavereset(OutputWeights,[OutputWeightsName '.dscalar.nii'],wbcommand);
unix([wbcommand ' -cifti-smoothing ' OutputWeightsName '.dscalar.nii ' num2str(RegularizerSigma) ' ' num2str(RegularizerSigma) ' COLUMN ' OutputWeightsName '.dscalar.nii -' hemisphereword '-surface ' Surface]);


end

