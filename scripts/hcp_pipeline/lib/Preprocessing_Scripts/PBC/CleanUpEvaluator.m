function [ output_args ] = CleanUpEvaluator(Subject,fMRIName,motionparameters,hp,TR,ICAs,signal,noise,dtseries,wbcommand,criterion,pngoutput,dtseriesout,ICADVARSout)

radius=50; %mm

confounds=load([motionparameters '.txt']);
[rmstotal rmstrans rmsrot rmscol mvm] = rdat_calculations(confounds(:,1:6),0,radius);
[drmstotal drmstrans drmsrot drmscol ddt_mvm] = rdat_calculations(confounds(:,7:12),0,radius);
dMotion=(sum(abs(ddt_mvm),2));


%%%%  read and prepare motion confounds
%confounds=normalise(confounds(:,std(confounds)>0.000001)); % remove empty columns
%confounds=normalise([confounds [zeros(1,size(confounds,2)); confounds(2:end,:)-confounds(1:end-1,:)] ]);
%confounds=normalise([confounds confounds.*confounds]);
save_avw(reshape(confounds',size(confounds,2),1,1,size(confounds,1)),[motionparameters '_temp'],'f',[1 1 1 TR]);
system(sprintf(['fslmaths ' motionparameters '_temp -bptf %f -1 ' motionparameters '_temp'],0.5*hp/TR));
confounds=reshape(read_avw([motionparameters '_temp']),size(confounds,2),size(confounds,1))';
unix(['rm ' motionparameters '_temp.nii.gz']);

%{
mvm = confounds(:,1:6);
mvm(:,1) = mvm(:,1)*(2*radius*pi/360);
mvm(:,2) = mvm(:,2)*(2*radius*pi/360);
mvm(:,3) = mvm(:,3)*(2*radius*pi/360);

dmvm = [mvm(2:end,:)-mvm(1:end-1,:);mvm(end,:)-mvm(end-1,:)]; %Check derivative calculation

dMotion = sum(abs(dmvm),2);
%}

cifti = ciftiopen(dtseries,wbcommand);

datamean=mean(mean(cifti.cdata));

a = cifti.cdata';
dIntensityOrig = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*1000; %Check derivative and scaling

signal = load(signal);
noise = load(noise);
ICAs = normalise(load(ICAs));

newcifti=cifti;

betaICA = pinv(ICAs) * cifti.cdata';                                   % beta for ICA (good *and* bad)
newcifti.cdata = cifti.cdata - (ICAs(:,noise) * betaICA(noise,:))';    % cleanup

a = newcifti.cdata';
dIntensityNew = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*1000; %Check derivative and scaling

%[n xoutII] = hist(dIntensityOrig,10);
%mII=xoutII(1)+criterion;

Nuisance = [ones(length(ICAs),1) ICAs(:,noise)];
scalemean = mean(dMotion);
dNuisance = sqrt(mean(([Nuisance(2:end,:)-Nuisance(1:end-1,:);Nuisance(end,:)-Nuisance(end-1,:)]).^2,2)); %Check derivative calculation
dNuisance = (dNuisance ./ mean(dNuisance)) .* scalemean; 

correlation = corrcoef([dMotion dIntensityOrig dIntensityNew dNuisance]);

TotalVariance = std(cifti.cdata,[],2);
GaussianNoiseVariance = std(cifti.cdata - (ICAs * betaICA)',[],2);
StructuredNoiseVariance = (std(cifti.cdata - (ICAs(:,signal) * betaICA(signal,:))',[],2)) - GaussianNoiseVariance;
BOLDSignalVariance = (std(cifti.cdata - (ICAs(:,noise) * betaICA(noise,:))',[],2)) - GaussianNoiseVariance;

TotalUnsharedVariance = GaussianNoiseVariance + StructuredNoiseVariance + BOLDSignalVariance;
TotalSharedVariance = TotalVariance - TotalUnsharedVariance;

BOLDCNR = BOLDSignalVariance ./ (GaussianNoiseVariance + StructuredNoiseVariance);
ICAEfficency = (BOLDSignalVariance + BOLDSignalVariance + StructuredNoiseVariance) ./ TotalSharedVariance;
ICAEfficency(TotalSharedVariance == 0) = 0;

MEAN = mean(cifti.cdata,2);
STD = TotalVariance;
COV = GaussianNoiseVariance ./ MEAN;
TSNR = MEAN ./ GaussianNoiseVariance;
CNR = (BOLDSignalVariance + StructuredNoiseVariance + TotalSharedVariance) ./ GaussianNoiseVariance;

betawbs = pinv((mean(newcifti.cdata,1)')-mean(mean(newcifti.cdata))) * newcifti.cdata';

statscifti = cifti;
statscifti.cdata = [MEAN STD COV TSNR CNR GaussianNoiseVariance betawbs' StructuredNoiseVariance BOLDSignalVariance TotalUnsharedVariance TotalSharedVariance BOLDCNR ICAEfficency];

meanTotalVariance = mean(TotalVariance);
meanGaussianNoiseVariance = mean(GaussianNoiseVariance);
meanStructuredNoiseVariance = mean(StructuredNoiseVariance);
meanBOLDSignalVariance = mean(BOLDSignalVariance);
meanTotalUnsharedVariance = mean(TotalUnsharedVariance); 
meanTotalSharedVariance = mean(TotalSharedVariance);
meanBOLDCNR = mean(BOLDCNR);
meanICAEfficency = mean(ICAEfficency);

reconcifti = cifti;
reconcifti.cdata = (ICAs(:,signal) * betaICA(signal,:))';
a = reconcifti.cdata';
dIntensityRecon = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*1000; %Check derivative and scaling

correlation = corrcoef([dMotion dIntensityOrig dIntensityNew dNuisance dIntensityRecon ((mean(cifti.cdata)/datamean)*1000)' ((mean(newcifti.cdata)/datamean)*1000)' ((mean(reconcifti.cdata)/datamean)*1000)']);

h = figure; subplot(2,1,1); plot(dMotion); hold on; plot(dNuisance, 'r'); axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); legend({'FD';['Nuisance: r=' num2str(correlation(1,4))]},'Location','Best'); title(['Subject: ' Subject '. Run: ' fMRIName '. Signal Components: ' num2str(length(signal)) '.']);
subplot(2,1,2); plot(dIntensityOrig, 'r'); hold on; plot(dIntensityNew, 'Color', [0 .75 0]); hold on; plot(dIntensityRecon, 'Color', [0 0 .75]); hold on; plot(criterion(:,ones(1,length(dIntensityNew))), 'k'); legend({['PreICA: r=' num2str(correlation(1,2))];['PostICA: r=' num2str(correlation(1,3))];['ReconICA: r=' num2str(correlation(1,5))]},'Location','Best'); axis([0 length(dMotion) 0 80]); xlabel(['TR' sprintf('\n') 'Variances: T=' num2str(meanTotalVariance,3) ' GN=' num2str(meanGaussianNoiseVariance,3) ' SN=' num2str(meanStructuredNoiseVariance,3) ' BS=' num2str(meanBOLDSignalVariance,3) ' US=' num2str(meanTotalUnsharedVariance,3) ' S=' num2str(meanTotalSharedVariance,3) ' CNR=' num2str(meanBOLDCNR,3) ' ICAE=' num2str(meanICAEfficency,3)]); ylabel('DVARS(\Delta%BOLDx10)'); title(['Frame Exclusion Criterion: ' num2str(criterion) '% BOLDX10. Number of Frames Excluded: ' num2str(length(find(dIntensityRecon >= criterion))) '. Percent: ' num2str((length(find(dIntensityRecon >= criterion))./length(dIntensityRecon))*100) '.']);
savefig(pngoutput,h,'-r300','png','-rgb');

%h = figure; subplot(2,1,1); plot(dMotion); hold on; axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); legend({'FD'},'Location','Best'); title(['Subject: ' Subject '. Run: ' fMRIName '. Signal Components: ' num2str(length(signal)) '.']);
%subplot(2,1,2); plot(dIntensityOrig, 'r'); hold on; plot(dIntensityNew, 'Color', [0 .75 0]); hold on; plot(dIntensityRecon, 'Color', [0 0 .75]); hold on; plot(criterion(:,ones(1,length(dIntensityNew))), 'k'); legend({['PreICA'];['PostICA'];['ReconICA']},'Location','Best'); axis([0 length(dMotion) 0 80]); xlabel(['TR']); ylabel('DVARS(\Delta%BOLDx10)'); title(['Frame Exclusion Criterion: ' num2str(criterion) '% BOLDX10. Number of Frames Excluded: ' num2str(length(find(dIntensityRecon >= criterion))) '. Percent: ' num2str((length(find(dIntensityRecon >= criterion))./length(dIntensityRecon))*100) '.']);
%savefig(pngoutput,h,'-r300','png','-rgb');

h = figure; subplot(2,1,1); plot(dMotion); hold on; plot(dNuisance, 'r'); axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); legend({'FD';['Nuisance: r=' num2str(correlation(1,4))]},'Location','Best'); title(['Subject: ' Subject '. Run: ' fMRIName '. Signal Components: ' num2str(length(signal)) '.']);
subplot(2,1,2); plot((mean(cifti.cdata) - mean(mean(cifti.cdata))), 'r'); hold on; plot((mean(newcifti.cdata) - mean(mean(newcifti.cdata))), 'Color', [0 .75 0]); hold on; plot(zeros(1,length(dIntensityNew)), 'k'); hold on; plot((mean(reconcifti.cdata) - mean(mean(reconcifti.cdata))), 'Color', [0 0 .75]); legend({['PreICA: r=' num2str(correlation(1,6))];['PostICA: r=' num2str(correlation(1,7))];['ReconICA: r=' num2str(correlation(1,8))]},'Location','Best'); axis([0 length(dMotion) -100 100]); xlabel('TR'); ylabel('DVARS(\Delta%BOLDx10)'); title(['Global Signal']);
savefig([pngoutput '_globalsignal'],h,'-r300','png','-rgb');

for i=1:length(signal)
    h = figure; subplot(2,1,1); plot(dMotion); hold on; axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); legend({'FD'},'Location','Best'); title(['Subject: ' Subject '. Run: ' fMRIName '. Signal Component #: ' num2str(signal(i)) '.']);
    a = ICAs(:,signal(i));
    dICA = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*1000;
    subplot(2,1,2); plot(dICA, 'Color', [0 0 .75]); hold on; axis([0 length(dMotion) 0 8]); xlabel('TR'); ylabel('DVARS(\Delta%BOLDx10)');
    savefig([ICADVARSout '/SignalICA' num2str(signal(i))],h,'-r300','png','-rgb');
end

for i=1:length(noise)
    h = figure; subplot(2,1,1); plot(dMotion); hold on; axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); legend({'FD'},'Location','Best'); title(['Subject: ' Subject '. Run: ' fMRIName '. Noise Component #: ' num2str(noise(i)) '.']);
    a = ICAs(:,noise(i));
    dICA = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*1000;
    subplot(2,1,2); plot(dICA, 'Color', [0 0 .75]); hold on; axis([0 length(dMotion) 0 8]); xlabel('TR'); ylabel('DVARS(\Delta%BOLDx10)');
    savefig([ICADVARSout '/NoiseICA' num2str(noise(i))],h,'-r300','png','-rgb');
end

stats = [Subject ',' fMRIName ',' num2str(length(signal)) ',' num2str(length(noise)) ',' num2str(length(signal)+length(noise)) ',' num2str(mean(dMotion),3) ',' num2str(std(mean(reconcifti.cdata)),3) ',' num2str(rmstotal,3) ',' num2str(meanTotalVariance,3) ',' num2str(meanGaussianNoiseVariance,3) ',' num2str(meanStructuredNoiseVariance,3) ',' num2str(meanBOLDSignalVariance,3) ',' num2str(meanTotalUnsharedVariance,3) ',' num2str(meanTotalSharedVariance,3) ',' num2str(meanBOLDCNR,3) ',' num2str(meanICAEfficency,3)];

unix([' echo ' stats ' > ' pngoutput '_stats.txt']);
    
ciftisave(statscifti,[pngoutput '_stats.dtseries.nii'],wbcommand);

ciftisave(newcifti,[dtseriesout '.dtseries.nii'],wbcommand);

ciftisave(reconcifti,[dtseriesout '_recon.dtseries.nii'],wbcommand);

reconciftigsr = reconcifti;

newciftigsr = newcifti;

reconciftigsr.cdata = reconcifti.cdata - ([ones(size(reconcifti.cdata,2),1) mean(reconcifti.cdata,1)'] * (pinv([ones(size(reconcifti.cdata,2),1) mean(reconcifti.cdata,1)']) * reconcifti.cdata'))';

newciftigsr.cdata = newcifti.cdata - ([ones(size(newcifti.cdata,2),1) mean(newcifti.cdata,1)'] * (pinv([ones(size(newcifti.cdata,2),1) mean(newcifti.cdata,1)']) * newcifti.cdata'))';

ciftisave(newciftigsr,[dtseriesout '_gsr.dtseries.nii'],wbcommand);

ciftisave(reconciftigsr,[dtseriesout '_recon_gsr.dtseries.nii'],wbcommand);

end

