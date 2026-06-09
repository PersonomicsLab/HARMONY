function [ output_args ] = MIGPlite(txtfile,wbcommand,dPCAint,dPCA,outputmgtrdtseries,outputPCA)

fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
I=randperm(length(txtfileArray));
for i=1:length(txtfileArray)
     R=I(i);
     dtseriesName = txtfileArray{R,1}
     dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
     grot=demean(double(dtseries.cdata)'); clear dtseries.cdata;
     if i == 1
     	[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  % var-norm
     	W=demean(grot); clear grot;
     elseif i > 1
     	[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  % var-norm
     	W=[W; demean(grot)]; clear grot;
     	[uu,dd]=eigs(W*W',min(dPCAint,size(W,1)-1));  W=uu'*W; clear uu; % reduce W to dPCAint eigenvectors                                % reduce working space (comment out for modeG)
     end    
end
BO = dtseries;
BO.cdata=W(1:min(dPCA,size(W,1)-1),:)';
ciftisave(BO,outputPCA,wbcommand);

BOMGTR = BO;
MGT = mean(BO.cdata,1)';

betaMGT = pinv(MGT) * BO.cdata';
BOMGTR.cdata = BO.cdata - (MGT * betaMGT)';

ciftisave(BOMGTR,outputmgtrdtseries,wbcommand); 

end

