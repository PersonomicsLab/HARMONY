function [ output_args ] = ExtractTopographicGradient(CIFTIROIs,RegressorROIs,GradientRegressors,inputdtseries,outputdscalarName,outputgradientName,wbcommand)
%Regress Mean Timeseries of ROI out of a Dense Timeseries
%   Detailed explanation goes here

%CIFTIROIs = ciftiopen(CIFTIROIs,wbcommand);
ciftiROIs = ciftiopen(CIFTIROIs,wbcommand);
RegressorROIs = ciftiopen(RegressorROIs,wbcommand);
GradientRegressors = ciftiopen(GradientRegressors,wbcommand);

cifti = ciftiopen(inputdtseries,wbcommand);

outputdscalar = ciftiopen(outputdscalarName,wbcommand);

CIFTIROIs = outputdscalar;

CIFTIROIs.cdata = single(zeros(size(CIFTIROIs.cdata,1),size(CIFTIROIs.cdata,2)));

for i=1:max(ciftiROIs.cdata)
    CIFTIROIs.cdata((ciftiROIs.cdata==i),i) = 1;
end

ciftiROIs.cdata = single(zeros(size(CIFTIROIs.cdata,1),sum(max(GradientRegressors.cdata))));

s=1;
for j=1:size(GradientRegressors.cdata,2)
    for i=1:max(GradientRegressors.cdata(:,j))
        ciftiROIs.cdata((GradientRegressors.cdata(:,j)==i),s) = 1;
        s=s+1;
    end
end

RegressorROIs.cdata = [RegressorROIs.cdata ciftiROIs.cdata];

outputgradient = ciftiopen(outputgradientName,wbcommand);

ROItimeseries = single(zeros(size(cifti.cdata,2),size(CIFTIROIs.cdata,2)));

for i=1:size(CIFTIROIs.cdata,2)
    ROItimeseries(:,i) = mean(cifti.cdata((CIFTIROIs.cdata(:,i) == 1),:));
end

for i=1:size(RegressorROIs.cdata,2)
    RegressorROItimeseries(:,i) = mean(cifti.cdata((RegressorROIs.cdata(:,i) == 1),:));
end


ResidualROItimeseries = single(zeros(size(cifti.cdata,2),size(CIFTIROIs.cdata,2)));

for i=1:size(CIFTIROIs.cdata,2)
    Columns = [];
    for j=1:size(CIFTIROIs.cdata,2)
        if ~(j == i)
            Columns = [Columns j];
        end
    end
    %ResidualROItimeseries(:,i) = ROItimeseries(:,i) - (ROItimeseries(:,Columns) * (pinv(ROItimeseries(:,Columns))*ROItimeseries(:,i)));
    %ResidualROItimeseries(:,i) = ResidualROItimeseries(:,i) - (RegressorROItimeseries * (pinv(RegressorROItimeseries)*ResidualROItimeseries(:,i)));
    ResidualROItimeseries(:,i) = ROItimeseries(:,i) - (RegressorROItimeseries * (pinv(RegressorROItimeseries)*ROItimeseries(:,i)));
    cifti.cdata = (cifti.cdata' - (RegressorROItimeseries * (pinv(RegressorROItimeseries)*cifti.cdata')))';
end

%ciftiout = CIFTIROIs;
%for i=1:size(CIFTIROIs.cdata,2)
  %ciftiout.cdata(:,i) = corr(cifti.cdata',ResidualROItimeseries(:,i));
%end
%Check Dims
%ciftiout.cdata = paircorr_mod(cifti.cdata',ResidualROItimeseries);
outputdscalar.cdata = atanh(paircorr_mod(cifti.cdata',ResidualROItimeseries)); %Correlation
%outputdscalar.cdata = (pinv(ResidualROItimeseries)*cifti.cdata')'; %Multiple regression
%for i=1:size(CIFTIROIs.cdata,2)
%  outputdscalar.cdata(:,i) = (pinv(ResidualROItimeseries(:,i))*cifti.cdata')';
%end



%[junk outputgradient.cdata] = max(ciftiout.cdata,[],2);
[junk outputgradient.cdata] = max(outputdscalar.cdata,[],2);

%ciftisave(ciftiout,outputdscalarName,wbcommand);
ciftisave(outputdscalar,outputdscalarName,wbcommand);
ciftisave(outputgradient,outputgradientName,wbcommand);

end

