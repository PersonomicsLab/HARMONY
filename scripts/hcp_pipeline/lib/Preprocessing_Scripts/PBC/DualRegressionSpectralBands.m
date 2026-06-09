function [ output_args ] = DualRegressionSpectralBands(dtseriesName,hp,lp,TR,wbcommand,melodic,ComponentList,dim)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

hp = load(hp);
lp = load(lp);

HP = hp ./ (2 * sqrt(2*log(2)));
LP = lp ./ (2 * sqrt(2*log(2)));

dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
tcs = normalise(dtseries.cdata,2);

BOdimX=size(dtseries.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(dtseries.cdata,2);
save_avw(reshape([dtseries.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[dtseriesName '_fakeNIFTI'],'f',[1 1 1 TR]);
unix([melodic ' -i ' dtseriesName '_fakeNIFTI -o ' dtseriesName '.ica -d -' num2str(dim) ' --nobet --report --Oall --tr=' num2str(TR)]);
unix(['rm ' dtseriesName '_fakeNIFTI.nii.gz']);
icacifti = dtseries;
ICAs = normalise(load([dtseriesName '.ica/melodic_mix']));
grot=reshape(read_avw([dtseriesName '.ica/melodic_oIC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[dtseriesName '.ica/melodic_oIC.dtseries.nii'],wbcommand); 
%meanspatial = mean(icacifti.cdata);
%spatialmaps = icacifti.cdata - meanspatial(ones(size(icacifti.cdata,1),1),:);
%spatialmaps = icacifti.cdata;
spatialmaps = normalise(icacifti.cdata,1);
grot=reshape(read_avw([dtseriesName '.ica/melodic_IC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[dtseriesName '.ica/melodic_IC.dtseries.nii'],wbcommand); 

for i = 1:size(icacifti.cdata,2)
    unix(['echo ' num2str(i) ' >> ' ComponentList]);
end

%Original Data Case
betatcs = pinv(spatialmaps) * tcs;
betatcs = normalise(betatcs,2);
betaICA = (pinv(betatcs)' * tcs')';                                   
out = dtseries;
out.cdata = betaICA;
ciftisave(out,[dtseriesName '.ica/melodic_oIC_all.dtseries.nii'],wbcommand); 

%All Noise Case
betaICA = pinv(ICAs) * tcs';
Noise = tcs - (ICAs * betaICA)';
tcs = Noise;
betatcs = pinv(spatialmaps) * tcs;  
betatcs = normalise(betatcs,2);
betaICA = (pinv(betatcs)' * tcs')';                                   
out = dtseries;
out.cdata = betaICA;
ciftisave(out,[dtseriesName '.ica/melodic_oIC_none.dtseries.nii'],wbcommand); 

tcs = normalise(dtseries.cdata,2);
%Filter Cases
matlabpool open
%%{
parfor i=1:length(hp)
    ptcs = tcs;
    save_avw(reshape([ptcs ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[dtseriesName '_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '_fakeNIFTI'],'f',[1 1 1 TR]);
    system(sprintf(['fslmaths ' dtseriesName '_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '_fakeNIFTI -bptf %f %f ' dtseriesName '_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '_fakeNIFTI'],HP(i)/TR,LP(i)/TR));
    grot=reshape(read_avw([dtseriesName '_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '_fakeNIFTI']),100*BOdimZnew,BOdimT); ptcs=grot(1:BOdimX,:);   
    unix(['rm ' dtseriesName '_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '_fakeNIFTI.nii.gz']);
    betatcs = pinv(spatialmaps) * ptcs;                                   
    betatcs = normalise(betatcs,2);
    betaICA = (pinv(betatcs)' * ptcs')';                                   
    out = dtseries;
    out.cdata = betaICA;
    ciftisave(out,[dtseriesName '.ica/melodic_oIC_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '.dtseries.nii'],wbcommand); 
    dlmwrite([dtseriesName '.ica/melodic_mix_hp' num2str(hp(i)) '_lp' num2str(lp(i))],betatcs', 'delimiter', '\t'); 
end
%%}

%{

%HARD CODED FILTER PATH%
filters = '/media/myelin/brainmappers/Connectome_Project/HCP_Phase2/Scripts/For_Matt/matts_filters.mat';
%HARD CODED FILTER PATH%

load(filters);
psi = [psi(:,4) psi(:,3) psi(:,2) psi(:,1)];
for i=1:size(psi,2)
    %ptcs = single(zeros(size(tcs)));
    parfor j=1:length(tcs)
        ptcs(j,:) = real(conv(tcs(j,:),psi(:,i),'valid'));
    end
    betatcs = pinv(spatialmaps) * ptcs;                                   
    betatcs = normalise(betatcs,2);
    betaICA = (pinv(betatcs)' * ptcs')';                                   
    out = dtseries;
    out.cdata = betaICA;
    ciftisave(out,[dtseriesName '.ica/melodic_oIC_hp' num2str(hp(i)) '_lp' num2str(lp(i)) '.dtseries.nii'],wbcommand); 
    dlmwrite([dtseriesName '.ica/melodic_mix_hp' num2str(hp(i)) '_lp' num2str(lp(i))],betatcs', 'delimiter', '\t'); 
end  
%}
  
matlabpool close
% tcs = real(conv(tcs(i),filter));

end

