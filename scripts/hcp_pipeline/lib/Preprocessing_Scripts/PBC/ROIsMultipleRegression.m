function [ output_args ] = ROIsMultipleRegression(CIFTIROIs,CIFTISignalToKeep,GradientRegressors,inputdtseries,outputdtseries,wbcommand)
%Regress Mean Timeseries of ROI out of a Dense Timeseries
%   Detailed explanation goes here

CIFTIROIs = ciftiopen(CIFTIROIs,wbcommand);
CIFTISignalToKeep = ciftiopen(CIFTISignalToKeep,wbcommand);
GradientRegressors = ciftiopen(GradientRegressors,wbcommand);

cifti = ciftiopen(inputdtseries,wbcommand);

ciftiROIs.cdata = single(zeros(size(CIFTIROIs.cdata,1),sum(max(GradientRegressors.cdata))));

s=1;
for j=1:size(GradientRegressors.cdata,2)
    for i=1:max(GradientRegressors.cdata(:,j))
        ciftiROIs.cdata((GradientRegressors.cdata(:,j)==i),s) = 1;
        s=s+1;
    end
end

CIFTIROIs.cdata = [CIFTIROIs.cdata(:,max(CIFTIROIs.cdata,[],1)==1) ciftiROIs.cdata];

%ROISignalToKeep = mean(cifti.cdata((CIFTISignalToKeep.cdata == 1),:))';

ROISignalToKeep = single(zeros(size(cifti.cdata,2),size(CIFTISignalToKeep.cdata,2)));

for i=1:size(CIFTISignalToKeep.cdata,2)
    ROISignalToKeep(:,i) = mean(cifti.cdata((CIFTISignalToKeep.cdata(:,i) == 1),:));
end

ROItimeseries = single(zeros(size(cifti.cdata,2),size(CIFTIROIs.cdata,2)));

for i=1:size(CIFTIROIs.cdata,2)
    ROItimeseries(:,i) = mean(cifti.cdata((CIFTIROIs.cdata(:,i) == 1),:));
    ROItimeseries(:,i) = ROItimeseries(:,i) - (ROISignalToKeep * (pinv(ROISignalToKeep)*ROItimeseries(:,i)));
end

ResidualROItimeseries = single(zeros(size(cifti.cdata,2),size(CIFTIROIs.cdata,2)));

%for i=1:size(CIFTIROIs.cdata,2)
%    Columns = [];
%    for j=1:size(CIFTIROIs.cdata,2)
%        if ~(j == i)
%            Columns = [Columns j];
%        end
%    end
%    ResidualROItimeseries(:,i) = ROItimeseries(:,i) - (ROItimeseries(:,Columns) * (pinv(ROItimeseries(:,Columns))*ROItimeseries(:,i)));
%end

ResidualROItimeseries = ROItimeseries;

ciftiout = cifti;
ciftiout.cdata = cifti.cdata - (ResidualROItimeseries * (pinv(ResidualROItimeseries)*cifti.cdata'))';

ciftisave(ciftiout,outputdtseries,wbcommand);
end

