function [totalvariance wbsvariance signalvariance structnoisevariance whitenoisevariance] = RestingStateVariance(dtseries,melodic_mix,mask,melodic_IC,signal,noise,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

%dtseries = ciftiopen(dtseries,wbcommand);
dtseries = niigzopen(dtseries);
dtseries.cdata = reshape(dtseries.img, size(dtseries.img,1)*size(dtseries.img,2)*size(dtseries.img,3),size(dtseries.img,4));

melodic_mix = load(melodic_mix);
signal = load(signal);
noise = load(noise);
%melodic_IC = ciftiopen(melodic_IC,wbcommand);
melodic_IC = niigzopen(melodic_IC);
melodic_IC.cdata = reshape(melodic_IC.img, size(melodic_IC.img,1)*size(melodic_IC.img,2)*size(melodic_IC.img,3),size(melodic_IC.img,4));
mask = niigzopen(mask);
mask = reshape(mask.img, size(mask.img,1)*size(mask.img,2)*size(mask.img,3),1);
mask = mask == 1;
dtseries.cdata=dtseries.cdata(mask,:);
melodic_IC.cdata=melodic_IC.cdata(mask,:);

totalvariance = mean(std(detrend(dtseries.cdata')',[],2));

wbs = mean(dtseries.cdata);
wbsvariance = std(detrend(wbs));

%signaltcs = pinv([ones(size(dtseries.cdata,1),1) melodic_IC.cdata(:,signal)])*dtseries.cdata;

%signalvariance = mean(std(signaltcs(2:end,:),[],2));

%structnoisetcs = pinv([ones(size(dtseries.cdata,1),1) melodic_IC.cdata(:,noise)])*dtseries.cdata;

%structnoisevariance = mean(std(structnoisetcs(2:end,:),[],2));

signaltcs = melodic_IC.cdata(:,signal) * melodic_mix(:,signal)';

signalvariance = mean(std(signaltcs,[],2));

structnoisetcs = melodic_IC.cdata(:,noise) * melodic_mix(:,noise)';

structnoisevariance = mean(std(structnoisetcs,[],2));

whitenoise = detrend(dtseries.cdata')' - ([ones(size(dtseries.cdata,2),1) melodic_mix detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))] * (pinv([ones(size(dtseries.cdata,2),1) melodic_mix detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))])*detrend(dtseries.cdata')))';
whitenoisevarianceall = std(whitenoise,[],2);
whitenoisevariance = mean(whitenoisevarianceall);

sumofvariance = wbsvariance + signalvariance + structnoisevariance + whitenoisevariance;

%cifti = dtseries;
%cifti.cdata = whitenoise;
%ciftisave(cifti,'test.dtseries.nii',wbcommand);

two = 1+1;

end

