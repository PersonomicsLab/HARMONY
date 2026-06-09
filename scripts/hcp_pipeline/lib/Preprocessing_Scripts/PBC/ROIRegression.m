function [ output_args ] = ROIRegression(ROI,inputdtseries,outputdtseries,wbcommand,Distortion,VN)
%Regress Mean Timeseries of ROI out of a Dense Timeseries
%   Detailed explanation goes here

ROI = ciftiopen(ROI,wbcommand);

ciftiin = ciftiopen(inputdtseries,wbcommand);

DistWeights=ones(length(ROI.cdata),1);
Distortion=ciftiopen(Distortion,wbcommand);
DistWeights(1:length(Distortion.cdata),1)=Distortion.cdata;

if strcmp(VN,'NO')
  ROItimeseries=(sum(ciftiin.cdata.*repmat(ROI.cdata.*DistWeights,1,size(ciftiin.cdata,2)),1)./sum(ROI.cdata.*DistWeights,1))';
elseif strcmp(VN,'YES')
  ROItimeseries=(sum((ciftiin.cdata./repmat(std(ciftiin.cdata,[],2),1,size(ciftiin.cdata,2))).*repmat(ROI.cdata.*DistWeights,1,size(ciftiin.cdata,2)),1)./sum(ROI.cdata.*DistWeights,1))';
end

ciftiout = ciftiin;
ciftiout.cdata = ciftiin.cdata - (ROItimeseries * (pinv(ROItimeseries)*ciftiin.cdata'))';

ciftisave(ciftiout,outputdtseries,wbcommand);
end

