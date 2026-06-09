function [ output_args ] = MakeAverageParcellatedConnectomes(txtfile,grouppconnbasename,wbcommand)

fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};

for i=1:length(txtfileArray)
    txtfileArray{i,1}
    pconn=ciftiopen([txtfileArray{i,1} '.pconn.nii'],wbcommand);
    netmat=pconn.cdata;
    netmat(eye(length(pconn.cdata))>0)=0;
    netmats(i,:)=reshape(netmat,1,length(netmat)*length(netmat));
end
[Z M]=nets_groupmean(double(netmats),0);
cii=pconn;
cii.cdata=single(Z);
cii.cdata(eye(length(netmat))>0)=max(max(Z));
ciftisave(cii,[grouppconnbasename '.pconn.nii'],wbcommand);
cii.cdata=single(M);
cii.cdata(eye(length(netmat))>0)=max(max(M));
ciftisave(cii,[grouppconnbasename '_mean.pconn.nii'],wbcommand);
end
