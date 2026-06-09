function [ output_args ] = LevelTwoThreeICA(txtfile,TR,wbcommand,melodic,ComponentList,dim,ICAFolder,outputdtseries)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};

for i=1:length(txtfileArray)
    dtseriesName = txtfileArray{i,1}
    dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
    stdcifti = std(dtseries.cdata,[],2);
    val = sum(stdcifti > 0)
    BOdimX=size(dtseries.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(dtseries.cdata,2);
    save_avw(reshape([dtseries.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[dtseriesName],'f',[1 1 1 TR]);
end
    
unix([melodic ' -i ' txtfile ' -a concat -o ' ICAFolder ' -d ' num2str(dim) ' --nobet --report --Oall --tr=' num2str(TR) ' --debug']);

for i=1:length(txtfileArray)
    dtseriesName = txtfileArray{i,1};
    unix(['rm ' dtseriesName '.nii.gz']);
end

icacifti = dtseries;
ICAs = normalise(load([ICAFolder '/melodic_mix']));
grot=reshape(read_avw([ICAFolder '/melodic_IC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[ICAFolder '/melodic_IC.dtseries.nii'],wbcommand); 
grot=reshape(read_avw([ICAFolder '/melodic_oIC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[ICAFolder '/melodic_oIC.dtseries.nii'],wbcommand); 

for i = 1:size(icacifti.cdata,2)
    unix(['echo ' num2str(i) ' >> ' ComponentList]);
end

reconcifti = icacifti;
betaICA = icacifti.cdata;
reconcifti.cdata = (ICAs * betaICA')';

MGT = mean(reconcifti.cdata,1)';

betaMGT = pinv(MGT) * reconcifti.cdata';
reconcifti.cdata = reconcifti.cdata - (MGT * betaMGT)';

ciftisave(reconcifti,outputdtseries,wbcommand); 

end

