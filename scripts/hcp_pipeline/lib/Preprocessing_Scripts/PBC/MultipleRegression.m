function [ output_args ] = MultipleRegression(CIFTIROIRegressors,GradientRegressors,ROI,RegressROI,inputdtseries,outputdtseries,wbcommand)
%Regress Mean Timeseries of ROI out of a Dense Timeseries
%   Detailed explanation goes here

CIFTIROIRegressors = ciftiopen(CIFTIROIRegressors,wbcommand);
GradientRegressors = ciftiopen(GradientRegressors,wbcommand);
ROI = ciftiopen(ROI,wbcommand);

cifti = ciftiopen(inputdtseries,wbcommand);

ciftiROIs.cdata = single(zeros(size(CIFTIROIRegressors.cdata,1),max(GradientRegressors.cdata)));

s=1;
for j=1:size(GradientRegressors.cdata,2)
    for i=1:max(GradientRegressors.cdata(:,j))
        ciftiROIs.cdata((GradientRegressors.cdata(:,j)==i),s) = 1;
        s=s+1;
    end
end

CIFTIROIRegressors.cdata = [CIFTIROIRegressors.cdata(:,max(CIFTIROIRegressors.cdata,[],1)==1) ciftiROIs.cdata];


ROItimeseries = single(zeros(size(cifti.cdata,2),size(CIFTIROIRegressors.cdata,2)));

for i=1:size(CIFTIROIRegressors.cdata,2)
    ROItimeseries(:,i) = mean(cifti.cdata((CIFTIROIRegressors.cdata(:,i) == 1),:));
end

ROI = mean(cifti.cdata(ROI.cdata == 1,:))';

switch RegressROI
    case 'YES'
    ResidualROItimeseries = ROItimeseries - (ROI * (pinv(ROI)*ROItimeseries));
    cifti.cdata = cifti.cdata - (ROI * (pinv(ROI)*cifti.cdata'))';
    
    ROItimeseries = ResidualROItimeseries;
    for i=1:size(CIFTIROIRegressors.cdata,2)
        Columns = [];
        for j=1:size(CIFTIROIRegressors.cdata,2)
            if ~(j == i)
                Columns = [Columns j];
            end
        end
        ResidualROItimeseries(:,i) = ROItimeseries(:,i) - (ROItimeseries(:,Columns) * (pinv(ROItimeseries(:,Columns))*ROItimeseries(:,i)));
    end

    case 'NO'        
    %ResidualROItimeseries = ROItimeseries;
    ResidualROItimeseries = single(zeros(size(cifti.cdata,2),size(CIFTIROIRegressors.cdata,2)));

    for i=1:size(CIFTIROIRegressors.cdata,2)
        Columns = [];
        for j=1:size(CIFTIROIRegressors.cdata,2)
            if ~(j == i)
                Columns = [Columns j];
            end
        end
        ResidualROItimeseries(:,i) = ROItimeseries(:,i) - (ROItimeseries(:,Columns) * (pinv(ROItimeseries(:,Columns))*ROItimeseries(:,i)));
    end

end
    
ciftiout = cifti;
ciftiout.cdata = (pinv(ResidualROItimeseries)*cifti.cdata')';

ciftisave(ciftiout,outputdtseries,wbcommand);
end

