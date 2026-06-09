function [ output_args ] = TopographicPreRegression(Regressors,SignalsToRemoveSTRING,inputdtseries,outputdtseriesName,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

Regressors=ciftiopen(Regressors,wbcommand);
inputdtseries=ciftiopen(inputdtseries,wbcommand);
outputdtseries=inputdtseries;

SignalsToRemoveCell = textscan(SignalsToRemoveSTRING,'%s','Delimiter','@');

for i=1:length(SignalsToRemoveCell{1,1})
    SignalsToRemove(i)=str2num(SignalsToRemoveCell{1,1}{i,1});
end

RegressorTCS=(pinv(Regressors.cdata) * demean(inputdtseries.cdata))';

OutMaps = ((pinv(RegressorTCS) * demean(inputdtseries.cdata')))';
outputTCS=(RegressorTCS(:,SignalsToRemove) * OutMaps(:,SignalsToRemove)')';
outputdtseries.cdata=inputdtseries.cdata - outputTCS;
ciftisave(outputdtseries,outputdtseriesName,wbcommand);

end

