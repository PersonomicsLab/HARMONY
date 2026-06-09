function [ output_args ] = CreateRestingStateFeatureSpace(IntputRestingTCS,InputParcellation,InputAdjacencyMatrix,InputAdjacencyReordering,wbcommand,RestingStateFeatures)

InputRestingTCS=ciftiopen(IntputRestingTCS,wbcommand);
InputParcellation=ciftiopen(InputParcellation,wbcommand);

InputAdjacencyMatrix = ciftiopen(InputAdjacencyMatrix,wbcommand);

InputAdjacencyReordering = load(InputAdjacencyReordering);

invInputAdjacencyReordering=InputAdjacencyReordering*0;
for i=1:length(InputAdjacencyReordering);
    ii=InputAdjacencyReordering(i);
    invInputAdjacencyReordering(ii)=i;
end

invInputAdjacencyMatrix=InputAdjacencyMatrix;
invInputAdjacencyMatrix.cdata=InputAdjacencyMatrix.cdata(invInputAdjacencyReordering,invInputAdjacencyReordering);

numAreas=max(InputParcellation.cdata);
AreasTCS=single(zeros(numAreas,size(InputRestingTCS.cdata,2)));
AreaPlusAdjacentTCS=single(zeros(numAreas,size(InputRestingTCS.cdata,2)));
for i=1:numAreas
    BorderAreas=find(invInputAdjacencyMatrix.cdata(i,:)>0);
    BorderAreas=[i BorderAreas];
    ROI=single(zeros(size(InputParcellation.cdata,1),size(InputParcellation.cdata,2)));
    for j=1:length(BorderAreas)
        ROI(InputParcellation.cdata==BorderAreas(j))=1;
    end
    AreasTCS(i,:)=mean(InputRestingTCS.cdata(InputParcellation.cdata==i,:));
    AreaPlusAdjacentTCS(i,:)=mean(InputRestingTCS.cdata(ROI==1,:));
end

FullCorr = FisherTransform(paircorr_mod(InputRestingTCS.cdata',AreasTCS'));

%FullCorr=single(zeros(size(InputRestingTCS.cdata,1),size(AreasTCS,1)));

%for i=1:numAreas
%    FullCorr(:,i)=(pinv(demean(AreasTCS(i,:),2)') * InputRestingTCS.cdata')';
%end

PartialCorr=single(zeros(size(FullCorr,1),size(FullCorr,2)));

%PartialCorr=(pinv(demean(AreasTCS,2)') * InputRestingTCS.cdata')';

%for i=1:numAreas
%    i
%    TCS=InputRestingTCS.cdata(InputParcellation.cdata==i,:);
%    Corrs=single(zeros(size(TCS,1),size(numAreas,2)));
%    for j=1:numAreas
%        j
%        One=demean(AreasTCS(setdiff([1:1:numAreas],[i j]),:),2)';
%        Two=pinv(One) * TCS';
%        Three=(One*Two)';
%        ResidTCS=TCS-Three;
%        One=demean(AreasTCS(setdiff([1:1:numAreas],[i j]),:),2)';
%        Two=pinv(One) * AreasTCS(j,:)';
%        Three=(One*Two)';
%        ResidAreaTCS=AreasTCS(j,:)-Three;
%        Corrs(:,j)=paircorr_mod(ResidTCS',ResidAreaTCS');
        %Corrs(:,j)=(pinv(demean(ResidAreaTCS,2)') * ResidTCS')';
%    end
%    PartialCorr(InputParcellation.cdata==i,:)=Corrs;
%end

for i=1:numAreas
    i
    One=demean(AreaPlusAdjacentTCS(i,:),2)';
    Two=pinv(One) * InputRestingTCS.cdata';
    Three=(One*Two)';
    ResidTCS=InputRestingTCS.cdata-Three;
    One=demean(AreaPlusAdjacentTCS(i,:),2)';
    Two=pinv(One) * AreasTCS(i,:)';
    Three=(One*Two)';
    ResidAreaTCS=AreasTCS(i,:)-Three;
    PartialCorr(:,i)=FisherTransform(paircorr_mod(ResidTCS',ResidAreaTCS'));
end
    
Output=InputRestingTCS;
Output.cdata=[FullCorr PartialCorr];
ciftisavereset(Output,RestingStateFeatures,wbcommand);

end

    %MGT = demean(mean(tcs,1))'; %One
    %betaMGT = pinv(MGT) * tcs'; %Two
    %MGTRtcs = tcs - (MGT * betaMGT)'; %Three
