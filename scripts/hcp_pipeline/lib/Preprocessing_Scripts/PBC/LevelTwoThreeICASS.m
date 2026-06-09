%function [ output_args ] = LevelTwoThreeICASS(txtfile,TR,wbcommand,melodic,ComponentList,dPCAint,dPCA,ICAdim,ICAFolder,outputrecondtseries,outputreconmgtrdtseries,outputPCA,FWHM,Threshold,left,right,AdditionalSigma,LowPass,RunPCA,RunICA)
function [ output_args ] = LevelTwoThreeICASS(txtfile,TR,wbcommand,melodic,ComponentList,dPCAint,dPCA,ICAdim,ICAFolder,outputmgtrdtseries,outputrecondtseries,outputreconmgtrdtseries,outputPCA,FWHM,Threshold,left,right,AdditionalSigma,LowPass,RunPCA,RunICA)

%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
Sigma = FWHM/(2*(sqrt(2*log(2))));

switch RunPCA
    case 'true'
fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
I=randperm(length(txtfileArray));
if length(txtfileArray) > 1
    for i=1:length(txtfileArray)
        R=I(i);
        dtseriesName = txtfileArray{R,1}
        dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
        rng shuffle
        RANDOMI = randi(1000000,1);
        rng shuffle
        RANDOMII = randi(1000000,1);
        if ~strcmp(AdditionalSigma,'NONE')
            ciftisave(dtseries,[dtseriesName '_tmp' num2str(RANDOMI) '.dtseries.nii'],wbcommand);
            unix([wbcommand ' -cifti-smoothing ' dtseriesName '_tmp' num2str(RANDOMI) '.dtseries.nii ' AdditionalSigma ' ' AdditionalSigma ' COLUMN ' dtseriesName '_tmp' num2str(RANDOMII) '.dtseries.nii -left-surface ' left ' -right-surface ' right]);
            dtseries = ciftiopen([dtseriesName '_tmp' num2str(RANDOMII) '.dtseries.nii'],wbcommand);
            unix(['rm ' dtseriesName '_tmp' num2str(RANDOMI) '.dtseries.nii ' dtseriesName '_tmp' num2str(RANDOMII) '.dtseries.nii']);    
        end
        if ~strcmp(LowPass,'NONE')
            LP = str2num(LowPass) ./ (2 * sqrt(2*log(2)));
            BOdimX=size(dtseries.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(dtseries.cdata,2);
            save_avw(reshape([dtseries.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[dtseriesName '_fakeNIFTI'],'f',[1 1 1 TR]);
            system(sprintf(['fslmaths ' dtseriesName '_fakeNIFTI -bptf %f %f ' dtseriesName '_fakeNIFTI'],-1,LP/TR));
            grot=reshape(read_avw([dtseriesName '_fakeNIFTI']),100*BOdimZnew,BOdimT); dtseries.cdata=grot(1:BOdimX,:);  clear grot;
            unix(['rm ' dtseriesName '_fakeNIFTI.nii.gz']);
        end

        %Steve Smith Group PCA Method 1
        %Ntime=size(dtseries.cdata,2);
        %grot = double(demean(dtseries.cdata'));
        %if i == 1
        %  W = grot; clear grot;
        %elseif i > 1
        %  W=[W; grot]; clear grot;
        %  [uu,dd]=eigs(W*W',Ntime*2-1);  W=uu'*W; clear uu;
        %end    
        %End Steve Smith Group PCA Method 1
        %Steve Smith Group PCA Method 2
        %Ntime=size(dtseries.cdata,2);
        %grot = double(demean(dtseries.cdata'));
        %dPCAint=4700;        % just less than one subject of 4 runs
        grot=demean(double(dtseries.cdata)'); clear dtseries.cdata;
        if i == 1
            %[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=std(grot-uu*ss*vv'); grot=grot./repmat(stddevs,size(grot,1),1); % var-norm
            [uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  % var-norm
            W=demean(grot); clear grot;
            Ntime=size(W,1);
        elseif i > 1
            %[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=std(grot-uu*ss*vv'); grot=grot./repmat(stddevs,size(grot,1),1); % var-norm
            [uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  % var-norm
            W=[W; demean(grot)]; clear grot;
            [uu,dd]=eigs(W*W',min(dPCAint,size(W,1)-1));  W=uu'*W; clear uu; % reduce W to dPCAint eigenvectors                                % reduce working space (comment out for modeG)
        end    
        %End Steve Smith Group PCA Method 2

    end
    %dPCA=4500;
    BO = dtseries;
    %BO.cdata=single(W(1:PCADim,:)');
    BO.cdata=W(1:min(dPCA,size(W,1)-1),:)';

else
    dtseriesName = txtfileArray{1,1}
    dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
    rng shuffle
    RANDOMI = randi(1000000,1);
    rng shuffle
    RANDOMII = randi(1000000,1);
    if ~strcmp(AdditionalSigma,'NONE')
        ciftisave(dtseries,[dtseriesName '_tmp' num2str(RANDOMI) '.dtseries.nii'],wbcommand);
        unix([wbcommand ' -cifti-smoothing ' dtseriesName '_tmp' num2str(RANDOMI) '.dtseries.nii ' AdditionalSigma ' ' AdditionalSigma ' COLUMN ' dtseriesName '_tmp' num2str(RANDOMII) '.dtseries.nii -left-surface ' left ' -right-surface ' right]);
        dtseries = ciftiopen([dtseriesName '_tmp' num2str(RANDOMII) '.dtseries.nii'],wbcommand);
        unix(['rm ' dtseriesName '_tmp' num2str(RANDOMI) '.dtseries.nii ' dtseriesName '_tmp' num2str(RANDOMII) '.dtseries.nii']);    
    end
    if ~strcmp(LowPass,'NONE')
        LP = str2num(LowPass) ./ (2 * sqrt(2*log(2)));
        BOdimX=size(dtseries.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(dtseries.cdata,2);
        save_avw(reshape([dtseries.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[dtseriesName '_fakeNIFTI'],'f',[1 1 1 TR]);
        system(sprintf(['fslmaths ' dtseriesName '_fakeNIFTI -bptf %f %f ' dtseriesName '_fakeNIFTI'],-1,LP/TR));
        grot=reshape(read_avw([dtseriesName '_fakeNIFTI']),100*BOdimZnew,BOdimT); dtseries.cdata=grot(1:BOdimX,:);  clear grot;
        unix(['rm ' dtseriesName '_fakeNIFTI.nii.gz']);
    end
    BO = dtseries;
    BO.cdata=demean(double(dtseries.cdata)')'; 
end
ciftisave(BO,outputPCA,wbcommand);

BOMGTR = BO;
MGT = mean(BO.cdata,1)';

betaMGT = pinv(MGT) * BO.cdata';
BOMGTR.cdata = BO.cdata - (MGT * betaMGT)';

ciftisave(BOMGTR,outputmgtrdtseries,wbcommand); 

    case 'false'
BO = ciftiopen(outputPCA,wbcommand);
end

BOdimX=size(BO.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(BO.cdata,2);

switch RunICA
    case 'true'

save_avw(reshape([BO.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[outputPCA '_d' num2str(ICAdim) '_fakeNIFTI'],'f',[1 1 1 TR]);

unix([melodic ' -i ' outputPCA '_d' num2str(ICAdim) '_fakeNIFTI -o ' ICAFolder ' -d ' num2str(ICAdim) ' --nobet --nomask --bgthreshold=-1e10 --report --Oall --tr=' num2str(TR) ' --nl=pow3 --debug']);

unix(['rm ' outputPCA '_d' num2str(ICAdim) '_fakeNIFTI.nii.gz']);

icacifti = BO;
ICAs = normalise(load([ICAFolder '/melodic_mix']));
grot=reshape(read_avw([ICAFolder '/melodic_IC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[ICAFolder '/melodic_IC.dtseries.nii'],wbcommand); 
grot=reshape(read_avw([ICAFolder '/melodic_oIC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
ciftisave(icacifti,[ICAFolder '/melodic_oIC.dtseries.nii'],wbcommand); 
unix([wbcommand ' -cifti-smoothing ' ICAFolder '/melodic_IC.dtseries.nii ' num2str(Sigma) ' ' num2str(Sigma/1.75) ' COLUMN ' ICAFolder '/melodic_IC_tmp.dtseries.nii -left-surface ' left ' -right-surface ' right]);
sZmaps = ciftiopen([ICAFolder '/melodic_IC_tmp.dtseries.nii'],wbcommand);
unix(['rm ' ICAFolder '/melodic_IC_tmp.dtseries.nii']);

class = (sum(abs(sZmaps.cdata) >= Threshold));
class = class > 0;

Signalmat = [];
Noisemat = [];

for j=1:length(class)
   if class(j) == 0
       Noisemat = [Noisemat j];
       unix(['echo ' num2str(j) ': Noise >> ' ComponentList]);
   else
       Signalmat = [Signalmat j];
       unix(['echo ' num2str(j) ': Signal >> ' ComponentList]);
   end
end

reconcifti = icacifti;
betaICA = icacifti.cdata;
reconcifti.cdata = (ICAs(:,class) * betaICA(:,class)')';

ciftisave(reconcifti,outputrecondtseries,wbcommand); 

MGT = mean(reconcifti.cdata,1)';

betaMGT = pinv(MGT) * reconcifti.cdata';
reconcifti.cdata = reconcifti.cdata - (MGT * betaMGT)';

ciftisave(reconcifti,outputreconmgtrdtseries,wbcommand); 

dlmwrite([ICAFolder '/Noise.txt'],Noisemat, 'delimiter', ' '); 
dlmwrite([ICAFolder '/Signal.txt'],Signalmat, 'delimiter', ' '); 
end

end

