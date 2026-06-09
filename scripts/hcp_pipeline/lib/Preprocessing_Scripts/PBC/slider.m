function [startr boxvals boxvals_h boxvals_p indmax]=slider(index,boxsize,tc,tmask,distmask,karray)

% sort by index
temp=[index(tmask) tc(tmask,:)];
temp=sortrows(temp);
indmax=temp(:,1);
temp(:,1)=[];

% obtain reference correlation values
startcorr=corrcoef(temp(1:boxsize,:));

% these are distance-dependent reference values (defining zero)
startr=zeros(numel(karray),1);
for k=karray
    startr(k,1)=mean(startcorr(distmask(:,:,k)));
end

% initialize variables
boxvals=NaN(numel(boxsize:size(temp,1)),numel(karray));
boxvals_h=boxvals;
boxvals_p=boxvals;

% calculate distance-dependent deltar
for j=boxsize:size(temp,1)
    tempr=corrcoef(temp((j-boxsize+1):j,:)); % 1:boxsize; 2:boxsize+1, etc.
    deltar=tempr-startcorr;
    for k=karray
        boxvals(j,k)=mean(deltar(distmask(:,:,k)));
        [boxvals_h(j,k) boxvals_p(j,k)]=ttest(deltar(triu(distmask(:,:,k))),0,.05,'both',1);
    end
end
boxvals(1:boxsize,:)=NaN;
end