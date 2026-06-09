cifti.cdata = BO.cdata; %Before any cleanup, but after highpass
ICAs = ICA; %After removal of motion confounds
confounds = confounds; %after expansion to 24 parameters and highpass

for i = 1:size(ICAs,2) %Make two arrays, one with signal and one with noise components from the length of ICAs and DDremove
    if [ ~ismember(i,DDremove) ]
        signal = [signal i];
    elseif [ ismember(i,DDremove) ]
        noise = [noise i];
    end
end

TotalVariance = std(cifti.cdata,[],2);
MRcifti.cdata = cifti.cdata - (confounds * (pinv(confounds) * cifti.cdata'))';
MRVariance = std(MRcifti.cdata,[],2);
MotionVariance = TotalVariance - MRVariance;
betaICA = pinv(ICAs) * MRcifti.cdata';                                   
UnstructuredNoiseVariance = std(MRcifti.cdata - (ICAs * betaICA)',[],2);
StructuredNoiseVariance = (std(MRcifti.cdata - (ICAs(:,signal) * betaICA(signal,:))',[],2)) - UnstructuredNoiseVariance;
BOLDSignalVariance = (std(MRcifti.cdata - (ICAs(:,noise) * betaICA(noise,:))',[],2)) - UnstructuredNoiseVariance;

TotalUnsharedVariance = UnstructuredNoiseVariance + StructuredNoiseVariance + BOLDSignalVariance;
TotalSharedVariance = TotalUnsharedVariance - MRVariance;

meanTotalVariance = mean(TotalVariance);
meanMotionVariance = mean(MotionVariance);
meanUnstructuredNoiseVariance = mean(UnstructuredNoiseVariance);
meanStructuredNoiseVariance = mean(StructuredNoiseVariance);
meanBOLDSignalVariance = mean(BOLDSignalVariance);
meanTotalUnsharedVariance = mean(TotalUnsharedVariance); 
meanTotalSharedVariance = mean(TotalSharedVariance);

names = ['Signal_ICAs,Noise_ICAs,Total_ICAs,TotalVariance,MotionVariance,UnstructuredNoiseVariance,StructuredNoiseVariance,BOLDSignalVariance,TotalUnsharedVariance,TotalSharedVariance'];

stats = [num2str(length(signal)) ',' num2str(length(noise)) ',' num2str(length(signal)+length(noise)) ',' num2str(meanTotalVariance,3) ',' num2str(meanMotionVariance,3) ',' num2str(meanUnstructuredNoiseVariance,3) ',' num2str(meanStructuredNoiseVariance,3) ',' num2str(meanBOLDSignalVariance,3) ',' num2str(meanTotalUnsharedVariance,3) ',' num2str(meanTotalSharedVariance,3)];

unix([' echo ' names ' > stats.txt']);
unix([' echo ' stats ' >> stats.txt']); %output the data somewhere
