function [ output_args ] = MakeAverageParcellatedConnectomesOld(txtfile,grouppconnbasename,wbcommand)

parpool
z=1;
zstr='_z';
fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};

groupmeanpconnout=cell(length(txtfileArray),1); 
groupallpconnout=cell(length(txtfileArray),1); 
parfor ii=1:length(txtfileArray)
    txtfilename = txtfileArray{ii,1};

    fid = fopen([txtfilename '.txt']);
    txtfilenameArray = textscan(fid,'%s');

    txtfilenameArray = txtfilenameArray{1,1};
    
    pconnout = cell(length(txtfilenameArray),1);
    for j=1:length(txtfilenameArray)
        pconnbasename = txtfilenameArray{j,1}
        pconnout{j,1} = MakeParcellatedConnectomes(pconnbasename,z,wbcommand);
    end
    
    meanpconnout = cell(length(pconnout{1,1}),1);
    for k=1:length(pconnout{1,1})
        meanpconnout{k,1}=pconnout{1,1}{k,1};
        meanpconnout{k,2}=pconnout{j,1}{k,2};
        for j=2:length(pconnout)
            meanpconnout{k,1}.cdata = meanpconnout{k,1}.cdata + pconnout{j,1}{k,1}.cdata;
        end
        meanpconnout{k,1}.cdata = meanpconnout{k,1}.cdata ./ length(pconnout);
        ciftisave(meanpconnout{k,1},[txtfilename zstr pconnout{j,1}{k,2} '.pconn.nii'],wbcommand);
    end
    
    groupmeanpconnout{ii,1} = meanpconnout;
    groupallpconnout{ii,1} = pconnout;
end

delete(gcp)

for k=1:length(groupmeanpconnout{1,1})
    netmats=single(zeros(length(txtfileArray),length(groupmeanpconnout{1,1}{k,1}.cdata)*length(groupmeanpconnout{1,1}{k,1}.cdata)));
    cii=groupmeanpconnout{1,1}{k,1};
    for i=1:length(txtfileArray)
        netmat=groupmeanpconnout{i,1}{k,1}.cdata;
        netmat(eye(length(groupmeanpconnout{1,1}{k,1}.cdata))>0)=0;
        netmats(i,:)=reshape(netmat,1,length(groupmeanpconnout{1,1}{k,1}.cdata)*length(groupmeanpconnout{1,1}{k,1}.cdata));
    end
    [Z M]=nets_groupmean(double(netmats),0);
    cii.cdata=single(Z);
    cii.cdata(eye(length(groupmeanpconnout{1,1}{k,1}.cdata))>0)=max(max(Z));
    ciftisave(cii,[grouppconnbasename '_group' zstr groupmeanpconnout{i,1}{k,2} '.pconn.nii'],wbcommand);
end

end

