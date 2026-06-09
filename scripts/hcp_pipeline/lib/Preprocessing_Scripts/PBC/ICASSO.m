function [ output_args ] = ICASSO(icafolder,inputdtseries,vn,dim,iterations,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
inputdtseries=ciftiopen(inputdtseries,wbcommand);
inputdtseries.cdata=demean(inputdtseries.cdata,2);
if ~strcmp(vn,'NONE')
   vn=ciftiopen(vn,wbcommand);
   inputdtseries.cdata=inputdtseries.cdata./repmat(vn.cdata,1,size(inputdtseries.cdata,2));
end


[iq, A, W, S, sR]=icasso(double(inputdtseries.cdata'),iterations,'approach','symm','g','pow3','lastEig',dim,'numOfIC',dim,'maxNumIterations',500,'vis','off');
%[iq, A, W, S, sR]=icasso(double(inputdtseries.cdata'),iterations,'approach','symm','g','pow3','lastEig',dim,'numOfIC',dim,'maxNumIterations',500);

R=sR.cluster.index.R(~isnan(sR.cluster.index.R));
%icasig=S;
%mix=A;
%icasig=(pinv(A)*inputdtseries.cdata');
STDs=std(A);
icasig = W * inputdtseries.cdata';
icasig = icasig .* repmat(STDs,size(icasig,2),1)';
%[icasig, A, W] = fastica(double(inputdtseries.cdata'),'approach','symm','g','pow3','lastEig',dim,'numOfIC',dim,'displayMode','off');


pos=max(icasig')>abs(min(icasig'));
neg=max(icasig')<abs(min(icasig'));
all=pos+neg*-1;

%mixsigns=A.*repmat(sign(mean(icasig')),size(A,1),1);
mixsigns=A.*repmat(sign(all),size(A,1),1);

%icasigsigns=icasig'.*repmat(sign(mean(icasig')),size(icasig',1),1);
icasigsigns=icasig'.*repmat(sign(all),size(icasig',1),1);

[SSTDs Is]=sort(std(icasigsigns,[],1),'descend');

for I=1:length(Is)
    SpatialMaps(:,I)=single(icasigsigns(:,Is(I)));
    mixTCS(:,I)=single(mixsigns(:,Is(I)));
    IQ(I)=iq(Is(I));
end

dof=size(mixTCS,1)-size(mixTCS,2)-1;
residuals=demean(inputdtseries.cdata,2)-SpatialMaps./(mean(STDs))*mixTCS';
pN=pinv(mixTCS); dpN=diag(pN*pN')';
t = SpatialMaps./(mean(STDs)) ./ sqrt(sum(residuals.^2,2)*dpN/dof);
Z = zeros(size(t));
Z(t>0) = -norminv(tcdf(-t(t>0),dof));
Z(t<0) = norminv(tcdf(t(t<0),dof));



newcii=inputdtseries;
newcii.cdata=SpatialMaps;

%mkdir(icafolder);
dlmwrite([icafolder '/melodic_mix'],mixTCS,'\t');
dlmwrite([icafolder '/iq.txt'],IQ,'\t');
dlmwrite([icafolder '/R.txt'],R,'\t');
ciftisavereset(newcii,[icafolder '/melodic_oIC.dtseries.nii'],wbcommand);
newcii.cdata=Z;
ciftisavereset(newcii,[icafolder '/melodic_IC.dtseries.nii'],wbcommand);
save([icafolder '/sR.mat'],'sR','-v7.3');


end

