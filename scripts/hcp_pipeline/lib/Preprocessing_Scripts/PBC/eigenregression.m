function [ output_args ] = eigenregression(inputspatialmaps,inputdtseries,outputspatialmaps,wbcommand)
%Perform Dual Regression

BO=ciftiopen(inputspatialmaps,wbcommand); GM=BO.cdata;
GM=GM.*repmat(sign(mean(GM)),size(GM,1),1)./repmat(max(abs(GM)),size(GM,1),1);


dtseries = ciftiopen(inputdtseries,wbcommand);

tcs = dtseries.cdata;

grot=demean(dtseries.cdata,2); %Check demean
NODEts=zeros(size(grot,2),size(GM,2));
    
for jj=1:size(GM,2)
        %jj
    [uu,ss,vv]=ss_svds(double(repmat(GM(:,jj),1,size(grot,2)).*grot) ,1);
    NODEts(:,jj)=sign(mean(uu))*ss*max(abs(uu))*vv;
end

NODETCS = NODEts';

out = BO;

betatcs = normalise(NODETCS,2);
%betaICA = (pinv(betatcs)' * tcs')';
betaICA = tcs * pinv(betatcs')';
out.cdata = betaICA;
ciftisave(out,outputspatialmaps,wbcommand); 



end
