function [ output_args ] = SpectralBands(dtseriesName,hp,lp,TR,wbcommand,melodic,ComponentList,dim)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

HP = hp ./ (2 * sqrt(2*log(2)));
LP = lp ./ (2 * sqrt(2*log(2)));

dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);

BOdimX=size(dtseries.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(dtseries.cdata,2);
save_avw(reshape([dtseries.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '_fakeNIFTI'],'f',[1 1 1 TR]);
system(sprintf(['fslmaths ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '_fakeNIFTI -bptf %f %f ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '_fakeNIFTI'],HP/TR,LP/TR));
grot=reshape(read_avw([dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '_fakeNIFTI']),100*BOdimZnew,BOdimT); dtseries.cdata=grot(1:BOdimX,:);  clear grot; 
ciftisave(dtseries,[dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.dtseries.nii'],wbcommand); 

unix([melodic ' -i ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '_fakeNIFTI -o ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.ica -d -' num2str(dim) ' --nobet --report --Oall --tr=' num2str(TR)]);
unix(['rm ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '_fakeNIFTI.nii.gz']);
icacifti = dtseries;
ICAs = load([dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.ica/melodic_mix']);
grot=reshape(read_avw([dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.ica/melodic_oIC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.ica/melodic_oIC.dtseries.nii'],wbcommand); 
grot=reshape(read_avw([dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.ica/melodic_IC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.ica/melodic_IC.dtseries.nii'],wbcommand); 

for i = 1:size(icacifti.cdata,2)
    unix(['echo ' num2str(i) ' >> ' ComponentList]);
end

unix([wbcommand ' -cifti-correlation ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.dtseries.nii ' dtseriesName '_hp' num2str(hp) '_lp' num2str(lp) '.dconn.nii -fisher-z']);

end

