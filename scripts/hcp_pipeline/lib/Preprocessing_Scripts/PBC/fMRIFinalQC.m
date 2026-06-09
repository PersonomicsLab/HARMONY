function [ output_args ] = fMRIFinalQC(Subject,fMRIName,motionparametersI,motionparametersII,ICAs,signal,noise,dtseries,wbcommand,output,BrainSize,HeadSize)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

confounds=load([motionparametersI '.txt']);
[rmstotal rmstrans rmsrot rmscol mvm] = rdat_calculations(confounds(:,1:6),0,50);
[drmstotal drmstrans drmsrot drmscol ddt_mvm] = rdat_calculations(confounds(:,7:12),0,50);
FD=(sum(abs(ddt_mvm),2));
confounds=load([motionparametersII '.txt']);
cifti = ciftiopen(dtseries,wbcommand);

signal = load(signal);
noise = load(noise);
ICAs = load(ICAs);

TotalVariance = std(cifti.cdata,[],2);
MRcifti.cdata = cifti.cdata - (confounds * (pinv(confounds) * cifti.cdata'))';
MRVariance = std(MRcifti.cdata,[],2);
MotionVariance = TotalVariance - MRVariance;
betaICA = pinv(ICAs) * MRcifti.cdata';                                   % beta for ICA (good *and* bad)
GaussianNoiseVariance = std(MRcifti.cdata - (ICAs * betaICA)',[],2);
StructuredNoiseVariance = (std(MRcifti.cdata - (ICAs(:,signal) * betaICA(signal,:))',[],2)) - GaussianNoiseVariance;
BOLDSignalVariance = (std(MRcifti.cdata - (ICAs(:,noise) * betaICA(noise,:))',[],2)) - GaussianNoiseVariance;

TotalUnsharedVariance = GaussianNoiseVariance + StructuredNoiseVariance + BOLDSignalVariance;
TotalSharedVariance = TotalUnsharedVariance - MRVariance;

OrigBOLDCNR = BOLDSignalVariance ./ (GaussianNoiseVariance + StructuredNoiseVariance + MotionVariance);
CleanBOLDCNR = BOLDSignalVariance ./ GaussianNoiseVariance;

MEAN = mean(cifti.cdata,2);
STD = TotalVariance;
COV = GaussianNoiseVariance ./ MEAN;
TSNR = MEAN ./ GaussianNoiseVariance;
CNR = (BOLDSignalVariance + StructuredNoiseVariance + MotionVariance) ./ GaussianNoiseVariance;

statscifti = cifti;
statscifti.cdata = [MEAN STD COV TSNR CNR GaussianNoiseVariance StructuredNoiseVariance BOLDSignalVariance MotionVariance TotalUnsharedVariance TotalSharedVariance OrigBOLDCNR CleanBOLDCNR];

ciftisave(statscifti,[output '_stats.dtseries.nii'],wbcommand);

meanTotalVariance = mean(TotalVariance);
meanMotionVariance = mean(MotionVariance);
meanGaussianNoiseVariance = mean(GaussianNoiseVariance);
meanStructuredNoiseVariance = mean(StructuredNoiseVariance);
meanBOLDSignalVariance = mean(BOLDSignalVariance);
meanTotalUnsharedVariance = mean(TotalUnsharedVariance); 
meanTotalSharedVariance = mean(TotalSharedVariance);
meanOrigBOLDCNR = mean(OrigBOLDCNR);
meanCleanBOLDCNR = mean(CleanBOLDCNR);

reconcifti = cifti;
reconcifti.cdata = (ICAs(:,signal) * betaICA(signal,:))';

stats = [Subject ',' fMRIName ',' BrainSize ',' HeadSize ',' num2str(length(signal)) ',' num2str(length(noise)) ',' num2str(length(signal)+length(noise)) ',' num2str(mean(FD),3) ',' num2str(rmstotal,3) ',' num2str(meanTotalVariance,3) ',' num2str(meanMotionVariance,3) ',' num2str(meanGaussianNoiseVariance,3) ',' num2str(meanStructuredNoiseVariance,3) ',' num2str(meanBOLDSignalVariance,3) ',' num2str(meanTotalUnsharedVariance,3) ',' num2str(meanTotalSharedVariance,3) ',' num2str(meanOrigBOLDCNR,3) ',' num2str(meanCleanBOLDCNR,3) ',' num2str(std(mean(cifti.cdata)),3) ',' num2str(std(mean(MRcifti.cdata)),3) ',' num2str(std(mean(reconcifti.cdata)),3)];

unix([' echo ' stats ' > ' output '_stats.txt']);

end

