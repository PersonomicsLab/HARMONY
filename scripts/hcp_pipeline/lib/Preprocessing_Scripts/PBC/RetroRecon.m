function [ output_args ] = RetroRecon(wbcommand,ICAFolder,outputPCA,outputrecondtseries,outputreconmgtrdtseries)

BO = ciftiopen(outputPCA,wbcommand);

BOdimX=size(BO.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(BO.cdata,2);

icacifti = BO;
ICAs = normalise(load([ICAFolder '/melodic_mix']));
grot=reshape(read_avw([ICAFolder '/melodic_oIC']),100*BOdimZnew,size(ICAs,2)); icacifti.cdata=grot(1:BOdimX,:);  clear grot;
OriginalFixSignal= load([ICAFolder '/Signal.txt']);
OriginalFixNoise = load([ICAFolder '/Noise.txt']);

ReclassifyAsSignal = load([ICAFolder '/ReclassifyAsSignal.txt']);
ReclassifyAsNoise = load([ICAFolder '/ReclassifyAsNoise.txt']);

HandSignal = [];
HandNoise = [];

for i=1:size(ICAs,2)
    %Signal
    if (ismember(i,OriginalFixSignal) && ~ismember(i,ReclassifyAsNoise)) || ismember(i,ReclassifyAsSignal)
        HandSignal = [HandSignal i];
    end
    %Noise
    if ismember(i,OriginalFixNoise) && ~ismember(i,ReclassifyAsSignal) || ismember(i,ReclassifyAsNoise)
        HandNoise = [HandNoise i];
    end
    if ismember(i,ReclassifyAsNoise) && ismember(i,ReclassifyAsSignal)
        disp(['Duplicate Component Error with Manual Classification on ICA: ' num2str(i)]);
    end
    if ~ismember(i,OriginalFixSignal) && ~ismember(i,OriginalFixNoise)
        disp(['Missing Component Error with Automatic Classification on ICA: ' num2str(i)]);
    end
    if ismember(i,OriginalFixSignal) && ismember(i,OriginalFixNoise)
        disp(['Duplicate Component Error with Automatic Classification on ICA: ' num2str(i)]);
    end
    if ~ismember(i,HandSignal) && ~ismember(i,HandNoise)
        disp(['Missing Component Error with Manual Classification on ICA: ' num2str(i)]);
    end
end

reconcifti = icacifti;
betaICA = icacifti.cdata;
reconcifti.cdata = (ICAs(:,HandSignal) * betaICA(:,HandSignal)')';

ciftisave(reconcifti,outputrecondtseries,wbcommand); 

MGT = mean(reconcifti.cdata,1)';

betaMGT = pinv(MGT) * reconcifti.cdata';
reconcifti.cdata = reconcifti.cdata - (MGT * betaMGT)';

ciftisave(reconcifti,outputreconmgtrdtseries,wbcommand); 

dlmwrite([ICAFolder '/HandNoise.txt'],HandNoise, 'delimiter', ' '); 
dlmwrite([ICAFolder '/HandSignal.txt'],HandSignal, 'delimiter', ' '); 
end

