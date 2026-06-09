function [pcorr,mtcs,mgrot] = rcorrcoef(tcs)

N=size(tcs,2);

grot=tcs;

mtcs=mean(grot,2); mgrot=grot- (mtcs * (pinv(mtcs)*grot));



grot=cov(mgrot);

grot=(grot ./ repmat(sqrt(abs(diag(grot))),1,N)) ./ repmat(sqrt(abs(diag(grot)))',N,1);  grot(eye(N)>0)=0;

pcorr=grot;
