function [ output_args ] = ROIEigenVectorRegression(CIFTIROI,inputdtseries,outputdtseries,wbcommand)
%Regress Mean Timeseries of ROI out of a Dense Timeseries
%   Detailed explanation goes here

CIFTIROI = ciftiopen(CIFTIROI,wbcommand);

cifti = ciftiopen(inputdtseries,wbcommand);

ROItimeseriesS = cifti.cdata((CIFTIROI.cdata == 1),:);

%ROItimeseriesS = double(demean(ROItimeseriesS'));

%[V,D] = eigs(ROItimeseriesS * ROItimeseriesS',1);

%ROItimeseries = V(:,1);

[junk ROItimeseries] = pca(ROItimeseriesS');

ROItimeseries = ROItimeseries(:,1);

%ROItimeseries = mean(ROItimeseriesS)';

ciftiout = cifti;
ciftiout.cdata = cifti.cdata - (ROItimeseries * (pinv(ROItimeseries)*cifti.cdata'))';

ciftisave(ciftiout,outputdtseries,wbcommand);
end

