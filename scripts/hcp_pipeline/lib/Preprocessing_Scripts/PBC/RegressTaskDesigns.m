function [ output_args ] = RegressTaskDesigns(CIFTIParams,CIFTIVolParams,DesignMatParams,OutputCIFTIName,OutputCIFTIVolName,OutputAllTaskBlocksRegressorsName,OutputTaskMaskName,wbcommand,InitialMaskNum)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

fid = fopen(CIFTIParams);
txtfileArrayCIFTI = textscan(fid,'%s');
txtfileArrayCIFTI = txtfileArrayCIFTI{1,1};

fid = fopen(CIFTIVolParams);
txtfileArrayCIFTIVol = textscan(fid,'%s');
txtfileArrayCIFTIVol = txtfileArrayCIFTIVol{1,1};

fid = fopen(DesignMatParams);
txtfileArrayDesignMat = textscan(fid,'%s');
txtfileArrayDesignMat = txtfileArrayDesignMat{1,1};

for i=1:length(txtfileArrayCIFTI)
    CIFTI{i}=ciftiopen(txtfileArrayCIFTI{i,1},wbcommand);
    CIFTIvol{i}=ciftiopen(txtfileArrayCIFTIVol{i,1},wbcommand);
    Design{i}=normalise(load(txtfileArrayDesignMat{i,1},wbcommand));
end

OutputCIFTI=CIFTI{1};
OutputCIFTIvol=CIFTIvol{1};

OutputCIFTI.cdata=[];
OutputCIFTIvol.cdata=[];
OutputAllTaskBlocksRegressors=[];
OutputTaskMask=[];
MaskNum=InitialMaskNum;
MeanSumCIFTI=0;
MeanSumCIFTIvol=0;

for i=1:length(txtfileArrayCIFTI)
    Derivatives=[];
    Regressors=[];
    AllTaskBlocksRegressors=[];
    MeanCIFTI=mean(CIFTI{i}.cdata,2);
    MeanSumCIFTI=MeanSumCIFTI+MeanCIFTI;
    MeanCIFTIvol=mean(CIFTIvol{i}.cdata,2);
    MeanSumCIFTIvol=MeanSumCIFTIvol+MeanCIFTIvol;
    OutputCIFTI.cdata=[OutputCIFTI.cdata (demean(CIFTI{i}.cdata,2)-(Design{i}*(pinv(Design{i})*demean(CIFTI{i}.cdata,2)'))')];
    OutputCIFTIvol.cdata=[OutputCIFTIvol.cdata (demean(CIFTIvol{i}.cdata,2)-(Design{i}*(pinv(Design{i})*demean(CIFTIvol{i}.cdata,2)'))')];
    for j=1:size(Design{i},2)
        if mod(j,2) == 0
            Derivatives(:,j)=Design{i}(:,j);
        else
            Regressors(:,j)=Design{i}(:,j);
        end
    end
    AllTaskBlocksRegressors(:,1)=sum(Regressors,2);
    AllTaskBlocksRegressors(:,2)=sum(Derivatives,2);
    OutputAllTaskBlocksRegressors=[OutputAllTaskBlocksRegressors ; AllTaskBlocksRegressors];
    TaskMask=single(ones(length(Design{i}),1))*MaskNum;
    if mod(i,2) == 0
        MaskNum=MaskNum+1;
    end
    OutputTaskMask=[OutputTaskMask ; TaskMask];
end
MeanCIFTI=MeanSumCIFTI./i;
MeanCIFTIvol=MeanSumCIFTIvol./i;

OutputCIFTI.cdata=OutputCIFTI.cdata+repmat(MeanCIFTI,1,size(OutputCIFTI.cdata,2));
OutputCIFTIvol.cdata=OutputCIFTIvol.cdata+repmat(MeanCIFTIvol,1,size(OutputCIFTIvol.cdata,2));

ciftisave(OutputCIFTI,OutputCIFTIName,wbcommand);
ciftisave(OutputCIFTIvol,OutputCIFTIVolName,wbcommand);

dlmwrite(OutputAllTaskBlocksRegressorsName,OutputAllTaskBlocksRegressors);
dlmwrite(OutputTaskMaskName,OutputTaskMask);

end

