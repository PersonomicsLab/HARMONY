function [ output_args ] = WishartFilter(InputBaseName,NumberOfIterations,SaveAll,Detrend,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
cii=ciftiopen([InputBaseName '.dtseries.nii'],wbcommand);

newcii=cii;

Out.data=cii.cdata;

if strcmp(Detrend,'YES')
  Detrend=1;
elseif strcmp(Detrend,'NO')
  Detrend=0;
elseif strcmp(Detrend,'MIGP')
  Detrend=-1;
end

if strcmp(SaveAll,'YES')
    for i=1:NumberOfIterations-1
        Out=icaDim(cii.cdata,Detrend,1,2,i);
        Log=[Out.calcDim Out.DOF Out.NewDOF Out.x(end) length(Out.VNDIM) Out.VNDIM(2)];
        dlmwrite([InputBaseName '_WF' num2str(NumberOfIterations) '.txt'],Log,'-append','delimiter','\t');
        newcii.cdata=Out.data; ciftisave(newcii,[InputBaseName '_WF' num2str(i) '.dtseries.nii'],wbcommand);
    end
end

Out=icaDim(cii.cdata,Detrend,1,2,NumberOfIterations);
Log=[Out.calcDim Out.DOF Out.NewDOF Out.x(end) length(Out.VNDIM) Out.VNDIM(2)];
dlmwrite([InputBaseName '_WF' num2str(NumberOfIterations) '.txt'],Log,'-append','delimiter','\t');
newcii.cdata=Out.data; ciftisave(newcii,[InputBaseName '_WF' num2str(NumberOfIterations) '.dtseries.nii'],wbcommand);
end

