function [ output_args ] = mMIGP(txtfile,wbcommand,dPCAint,dPCA,outputPCA)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
for i=1:length(txtfileArray)
    %Steve Smith Group PCA Combine
    dtseriesName = txtfileArray{i,1}
    dtseries = ciftiopen([dtseriesName],wbcommand);
    grot=double(dtseries.cdata)'; clear dtseries.cdata;
    if i == 1
        W=grot; clear grot;
    elseif i > 1
        W=[W; grot]; clear grot;
        [uu,dd]=eigs(W*W',min(dPCAint,size(W,1)-1));  W=uu'*W; clear uu dd; % reduce W to dPCAint eigenvectors                                % reduce working space (comment out for modeG)
    end    
    %End Steve Smith Group PCA Combine

end

BO = dtseries;
BO.cdata=single(W(1:dPCA,:)');
ciftisave(BO,outputPCA,wbcommand);

end

