function [ output_args ] = DualRegressionTest(inputdtseries,SpatialMapsList,outputcorrelationsName,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

%parpool

fid = fopen(SpatialMapsList);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
SpatialMapsList = txtfileArray;
clear txtfileArray;

BO=ciftiopen(inputdtseries,wbcommand); %for all spatial regressions demean vertically (each spatial map) demean(BO.cdata)
outputcorrelations=BO;
outputcorrelations.cdata=single(zeros(length(BO.cdata),length(SpatialMapsList)));

for i=1:length(SpatialMapsList)
inputspatialmaps=SpatialMapsList{i};
inputspatialmaps
BOGM=ciftiopen(inputspatialmaps,wbcommand); OUTBO=BOGM; GM=BOGM.cdata; clear BOGM;
GM=GM.*repmat(sign(mean(GM)),size(GM,1),1)./repmat(max(abs(GM)),size(GM,1),1);  % make all individual group maps have a positive peak, and of peak height=1
     % although Giles thinks we should use sign(prctile(GM,95)) instead of sign(mean(GM))


BO.cdata=normalise(BO.cdata,2);
NODEts=demean((pinv(demean(GM))*demean(BO.cdata))');
betaICA = ((pinv(NODEts) * demean(BO.cdata')))';
parfor j=1:length(betaICA)
    var(j)=atanh(corr(betaICA(j,:)',GM(j,:)')); %Correlate low dimensional individual subjects maps with group maps to find likely misaligned regions
end

outputcorrelations.cdata(:,i)=var';

end

outputcorrelations.cdata=outputcorrelations.cdata./repmat(mean(outputcorrelations.cdata,1),length(outputcorrelations.cdata),1);

ciftisavereset(outputcorrelations,outputcorrelationsName,wbcommand);
%delete(gcp);

end


