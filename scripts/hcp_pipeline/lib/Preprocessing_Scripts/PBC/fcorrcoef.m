function [pcorr] = fcorrcoef(tcs)

N=size(tcs,2);

grot=tcs;

grot=cov(grot);

grot=(grot ./ repmat(sqrt(abs(diag(grot))),1,N)) ./ repmat(sqrt(abs(diag(grot)))',N,1);  grot(eye(N)>0)=0;

pcorr=grot;
