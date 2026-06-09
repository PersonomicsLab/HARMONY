function RestingStateStats(motionparameters,hp,TR,ICAs,noiselist,wbcommand,inputdtseries,bias)
%no extension on input motionparameters, dtseries, or nifti
%use highpassed data as inputs

%
% fix_clean(fixlist,aggressive,domot,hp) - apply the FIX cleanup to filtered_func_data
%
% fixlist is a vector of which ICA components to remove (starting at 1 not 0)
%
% aggressive = 0 or 1 - this controls whether cleanup is aggressive (all variance in confounds) or not (only unique variance)
%
% mot = 0 or 1 - this controls whether to regress motion parameters out of the data (24 regressors)
%
% hp determines what highpass filtering had been applied to the data (and so will get applied to the motion confound parameters)
% hp=-1 no highpass
% hp=0 linear trend removal
% hp>0 the fullwidth (2*sigma) of the highpass, in seconds (not TRs)
%

%function fix_clean(fixlist,aggressive,domot,hp)

%%% setup the following variables for your site
%CIFTI='/media/1TB/matlabsharedcode';
WBC=wbcommand;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%  read set of bad components
DDremove=load(noiselist);

%%%%  find TR of data
%[grot,TR]=system('fslval filtered_func_data pixdim4'); TR=str2num(TR)

%%%%  read and highpass CIFTI version of the data if it exists
%DObrainord=0;
%if exist('Atlas.dtseries.nii','file') == 2
  %DObrainord=1;
  %path(path,CIFTI);
  BO=ciftiopen([inputdtseries '.dtseries.nii'],WBC);
  bias=ciftiopen(bias,WBC);
  BO.cdata=BO.cdata.*repmat(bias.cdata,1,size(BO.cdata,2));
  MEAN = mean(BO.cdata,2);
  STD=std(BO.cdata,[],2);
  BO.cdata = demean(BO.cdata,2);
  OriginalTCS=BO.cdata;
  %if hp==0
    %BO.cdata=detrend(BO.cdata')';
  %end
  %if hp>0
    BOdimX=size(BO.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(BO.cdata,2);
    save_avw(reshape([BO.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[inputdtseries '_fakeNIFTI'],'f',[1 1 1 TR]);
    system(sprintf(['fslmaths ' inputdtseries '_fakeNIFTI -bptf %f -1 ' inputdtseries '_fakeNIFTI'],0.5*hp/TR));
    grot=reshape(read_avw([inputdtseries '_fakeNIFTI']),100*BOdimZnew,BOdimT);  BO.cdata=grot(1:BOdimX,:);  clear grot;
    unix(['rm ' inputdtseries '_fakeNIFTI.nii.gz']);    
    HighPassTCS=BO.cdata;
    %ciftisave(BO,[inputdtseries '_hp' hp '.dtseries.nii'],WBC);
  %end
%end

%%%%  read NIFTI version of the data
%cts=read_avw(inputnifti);
%ctsX=size(cts,1); ctsY=size(cts,2); ctsZ=size(cts,3); ctsT=size(cts,4); 
%cts=reshape(cts,ctsX*ctsY*ctsZ,ctsT)';

%%%%  read and prepare motion confounds
confounds=[];
%if domot == 1
  confounds=load([motionparameters '.txt']);
  confounds=normalise(confounds(:,std(confounds)>0.000001)); % remove empty columns
  confounds=normalise([confounds [zeros(1,size(confounds,2)); confounds(2:end,:)-confounds(1:end-1,:)] ]);
  confounds=normalise([confounds confounds.*confounds]);
  %if hp==0
    %confounds=detrend(confounds);
  %end
  %if hp>0
    save_avw(reshape(confounds',size(confounds,2),1,1,size(confounds,1)),[motionparameters '_fakeNIFTI'],'f',[1 1 1 TR]);
    system(sprintf(['fslmaths ' motionparameters '_fakeNIFTI -bptf %f -1 ' motionparameters '_fakeNIFTI'],0.5*hp/TR));
    confounds=normalise(reshape(read_avw([motionparameters '_fakeNIFTI']),size(confounds,2),size(confounds,1))');
    unix(['rm ' motionparameters '_fakeNIFTI.nii.gz']);
    %dlmwrite([motionparameters '_Volterra24_hp2000.txt'],confounds, 'delimiter', ' ');
  %end
%end

%%%%  read ICA component timeseries
ICA=normalise(load(sprintf(ICAs)));

%%%%  do the cleanup
%if aggressive == 1
%  sprintf('aggressive cleanup')
%  confounds=[confounds ICA(:,DDremove)];
%  cts = cts - (confounds * (pinv(confounds) * cts));
%  if DObrainord == 1
%    BO.cdata = BO.cdata - (confounds * (pinv(confounds) * BO.cdata'))';
%  end
%else
%  sprintf('unaggressive cleanup')
%  if domot == 1
    % aggressively regress out motion parameters from ICA and from data
    ICA = ICA - (confounds * (pinv(confounds) * ICA));
    %dlmwrite([ICAs '_mr'],ICA, 'delimiter', ' ');
    %cts = cts - (confounds * (pinv(confounds) * cts));
    %save_avw(reshape(cts',ctsX,ctsY,ctsZ,ctsT),[inputnifti '_mr'],'f',[1 1 1 1]);
    %unix(['fslcpgeom ' inputnifti ' ' inputnifti '_mr']);
%    if DObrainord == 1
      ICAs = ICA;
      noise = DDremove;
      total = [1:1:size(ICA,2)];
      signal = total(~ismember(total,noise));
      BO.cdata = BO.cdata - (confounds * (pinv(confounds) * BO.cdata'))';
      %ciftisave(BO,[inputdtseries '_mr.dtseries.nii'],WBC);
      PostMotionTCS = BO.cdata;

%    end
%  end
  %betaICA = pinv(ICA) * cts;                              % beta for ICA (good *and* bad)
  %cts = cts - (ICA(:,DDremove) * betaICA(DDremove,:));    % cleanup
%save_avw(reshape(cts',ctsX,ctsY,ctsZ,ctsT),[inputnifti '_mr_clean'],'f',[1 1 1 1]);
%unix(['fslcpgeom ' inputnifti ' ' inputnifti '_mr_clean']);
 
%  if DObrainord == 1
    betaICA = pinv(ICA) * BO.cdata';                                   % beta for ICA (good *and* bad)
    BO.cdata = BO.cdata - (ICA(:,DDremove) * betaICA(DDremove,:))';    % cleanup
    CleanedTCS = BO.cdata;
    %ciftisave(BO,[inputdtseries '_mr_clean.dtseries.nii'],WBC);

%  end
%end

%%%% save cleaned data to file
%save_avw(reshape(cts',ctsX,ctsY,ctsZ,ctsT),'filtered_func_data_clean','f',[1 1 1 1]);
%system('fslcpgeom filtered_func_data filtered_func_data_clean');
%if DObrainord == 1
  %ciftisave(BO,'Atlas_clean.dtseries.nii',WBC);
%end

%MGT Regression

%MGT = mean(BO.cdata,1)';

%betaMGT = pinv(MGT) * cts;                              
%cts = cts - (MGT * betaMGT);    
%save_avw(reshape(cts',ctsX,ctsY,ctsZ,ctsT),[inputnifti '_mr_clean_mgtr'],'f',[1 1 1 1]);
%unix(['fslcpgeom ' inputnifti ' ' inputnifti '_mr_clean_mgtr']);

%betaMGT = pinv(MGT) * BO.cdata';
%BO.cdata = BO.cdata - (MGT * betaMGT)';
%ciftisave(BO,[inputdtseries '_mr_clean_mgtr.dtseries.nii'],WBC);



OriginalVariance=var(OriginalTCS,[],2);
[OriginalMGTRtcs OriginalMGT OriginalbetaMGT OriginalMGTVariance] = MGTR(OriginalTCS);

%HighPassVariance=var(OriginalTCS,[],2) - var(HighPassTCS,[],2);
HighPassVariance=var((OriginalTCS - HighPassTCS),[],2);
[HighPassMGTRtcs HighPassMGT HighPassbetaMGT HighPassMGTVariance] = MGTR(HighPassTCS);

MotionVariance=var(HighPassTCS,[],2) - var(PostMotionTCS,[],2);
[PostMotionMGTRtcs PostMotionMGT PostMotionbetaMGT PostMotionMGTVariance] = MGTR(PostMotionTCS);

betaICA = pinv(ICAs) * PostMotionTCS';
UnstructuredNoiseVariance = var(PostMotionTCS - (ICAs * betaICA)',[],2);
StructuredNoiseVariance = (var(PostMotionTCS - (ICAs(:,signal) * betaICA(signal,:))',[],2)) - UnstructuredNoiseVariance;
BOLDVariance = (var(PostMotionTCS - (ICAs(:,noise) * betaICA(noise,:))',[],2)) - UnstructuredNoiseVariance;

%demeanBO.cdata=demean(BO.cdata')';
%MGT = mean(demeanBO.cdata,1)';
%betaMGT = pinv(MGT) * demeanBO.cdata';
%mgtrBO.cdata = BO.cdata - (MGT * betaMGT)';
[CleanedMGTRtcs CleanedMGT CleanedbetaMGT CleanedMGTVariance] = MGTR(CleanedTCS);
%SSBOLDVar = var(MGTRtcs,[],2) - UnstructuredNoiseVariance;

%TotalUnsharedVariance = UnstructuredNoiseVariance + StructuredNoiseVariance + MGTVar + SSBOLDVar + MotionVariance + HighPassVariance;
TotalUnsharedVariance = UnstructuredNoiseVariance + StructuredNoiseVariance + BOLDVariance + MotionVariance + HighPassVariance;
TotalSharedVariance = OriginalVariance - TotalUnsharedVariance;

COV = sqrt(UnstructuredNoiseVariance) ./ MEAN;
COV(isnan(COV)) = 0; 
TSNR = MEAN ./ sqrt(UnstructuredNoiseVariance);
TSNR(isnan(TSNR)) = 0;
CNR = sqrt(BOLDVariance ./ UnstructuredNoiseVariance);
CNR(isnan(CNR)) = 0;
%SSBOLDVarianceRatio = SSBOLDVar ./ (UnstructuredNoiseVariance + BOLDVariance);
%SSBOLDVarianceRatio(isnan(SSBOLDVarianceRatio)) = 0;

HighPassVarianceRatio=HighPassVariance./OriginalVariance;
HighPassVarianceRatio(isnan(HighPassVarianceRatio)) = 0;
MotionVarianceRatio=MotionVariance./OriginalVariance;
MotionVarianceRatio(isnan(MotionVarianceRatio)) = 0;
StructuredNoiseVarianceRatio=StructuredNoiseVariance./OriginalVariance;
StructuredNoiseVarianceRatio(isnan(StructuredNoiseVarianceRatio)) = 0;
BOLDVarianceRatio=BOLDVariance./OriginalVariance;
BOLDVarianceRatio(isnan(BOLDVarianceRatio)) = 0;
UnstructuredNoiseVarianceRatio=UnstructuredNoiseVariance./OriginalVariance;
UnstructuredNoiseVarianceRatio(isnan(UnstructuredNoiseVarianceRatio)) = 0;
OriginalMGTVarianceRatio=OriginalMGTVariance./OriginalVariance;
OriginalMGTVarianceRatio(isnan(OriginalMGTVarianceRatio)) = 0;
HighPassMGTVarianceRatio=HighPassMGTVariance./OriginalVariance;
HighPassMGTVarianceRatio(isnan(HighPassMGTVarianceRatio)) = 0;
MotionMGTVarianceRatio=PostMotionMGTVariance./OriginalVariance;
MotionMGTVarianceRatio(isnan(MotionMGTVarianceRatio)) = 0;
CleanedMGTVarianceRatio=CleanedMGTVariance./OriginalVariance;
CleanedMGTVarianceRatio(isnan(CleanedMGTVarianceRatio)) = 0;
 
statscifti = BO;
%statscifti.cdata = [MEAN STD COV TSNR OriginalVariance HighPassVariance MotionVariance StructuredNoiseVariance BOLDVariance MGTVar SSBOLDVar UnstructuredNoiseVariance TotalSharedVariance BOLDVarianceRatio SSBOLDVarianceRatio];
statscifti.cdata = [MEAN STD COV TSNR OriginalVariance HighPassVariance MotionVariance StructuredNoiseVariance BOLDVariance UnstructuredNoiseVariance TotalSharedVariance CNR OriginalMGTVariance HighPassMGTVariance PostMotionMGTVariance CleanedMGTVariance OriginalbetaMGT HighPassbetaMGT PostMotionbetaMGT CleanedbetaMGT HighPassVarianceRatio MotionVarianceRatio StructuredNoiseVarianceRatio BOLDVarianceRatio UnstructuredNoiseVarianceRatio OriginalMGTVarianceRatio HighPassMGTVarianceRatio MotionMGTVarianceRatio CleanedMGTVarianceRatio];


meanMEAN = mean(MEAN);
meanSTD = mean(STD);
meanCOV = mean(COV); 
meanTSNR = mean(TSNR);

meanOriginalVariance = mean(OriginalVariance);
meanHighPassVariance = mean(HighPassVariance);
meanMotionVariance = mean(MotionVariance);
meanUnstructuredNoiseVariance = mean(UnstructuredNoiseVariance);
meanStructuredNoiseVariance = mean(StructuredNoiseVariance);
meanBOLDVariance = mean(BOLDVariance);
meanTotalSharedVariance = mean(TotalSharedVariance);
meanCNR = mean(CNR);
meanOriginalMGTVariance = mean(OriginalMGTVariance);
meanHighPassMGTVariance = mean(HighPassMGTVariance);
meanPostMotionMGTVariance = mean(PostMotionMGTVariance);
meanCleanedMGTVariance = mean(CleanedMGTVariance);
meanOriginalbetaMGT = mean(OriginalbetaMGT);
meanHighPassbetaMGT = mean(HighPassbetaMGT);
meanPostMotionbetaMGT = mean(PostMotionbetaMGT);
meanCleanedbetaMGT = mean(CleanedbetaMGT);
meanHighPassVarianceRatio = mean(HighPassVarianceRatio);
meanMotionVarianceRatio = mean(MotionVarianceRatio);
meanStructuredNoiseVarianceRatio = mean(StructuredNoiseVarianceRatio);
meanBOLDVarianceRatio = mean(BOLDVarianceRatio);
meanUnstructuredNoiseVarianceRatio = mean(UnstructuredNoiseVarianceRatio);
meanOriginalMGTVarianceRatio = mean(OriginalMGTVarianceRatio);
meanHighPassMGTVarianceRatio = mean(HighPassMGTVarianceRatio);
meanMotionMGTRVarianceRatio = mean(MotionMGTVarianceRatio);
meanCleanedMGTRVarianceRatio = mean(CleanedMGTVarianceRatio);


%meanMGTVar = mean(MGTVar);
%meanSSBOLDVar = mean(SSBOLDVar);
%meanSSBOLDVarianceRatio = mean(SSBOLDVarianceRatio);

%statsI = ['TCSName,NumSignal,NumNoise,NumTotal,MEAN,STD,COV,TSNR,OrigVar,HPVar,MotionVar,StructNoiseVar,BOLDVar,MGTVar,SSBOLDVar,UnstructNoiseVar,TotalSharedVar,BOLDVarRatio,SSBOLDVarRatio'];
statsI = ['TCSName,NumSignal,NumNoise,NumTotal,MEAN,STD,COV,TSNR,OrigVar,HPVar,MotionVar,StructNoiseVar,BOLDVar,UnstructNoiseVar,TotalSharedVar,CNR,OriginalMGTVar,HighPassMGTVar,PostMotionMGTVar,CleanedMGTVar,OriginalbetaMGT,HighPassbetaMGT,PostMotionbetaMGT,CleanedbetaMGT,HighPassVarianceRatio,MotionVarianceRatio,StructuredNoiseVarianceRatio,BOLDVarianceRatio,UnstructuredNoiseVarianceRatio,OriginalMGTVarianceRatio,HighPassMGTVarianceRatio,MotionMGTRVarianceRatio,CleanedMGTRVarianceRatio'];
%statsII = [inputdtseries ',' num2str(length(signal)) ',' num2str(length(noise)) ',' num2str(length(signal)+length(noise)) ',' num2str(meanMEAN,5) ',' num2str(meanSTD,3) ',' num2str(meanCOV,3)  ',' num2str(meanTSNR,3)  ',' num2str(meanOriginalVariance,6) ',' num2str(meanHighPassVariance,6) ',' num2str(meanMotionVariance,6) ',' num2str(meanStructuredNoiseVariance,6) ',' num2str(meanBOLDVariance,6) ',' num2str(meanUnstructuredNoiseVariance,6) ',' num2str(meanTotalSharedVariance,6) ',' num2str(meanBOLDVarianceRatio,3)];
statsII = [inputdtseries ',' num2str(length(signal)) ',' num2str(length(noise)) ',' num2str(length(signal)+length(noise)) ',' num2str(meanMEAN,5) ',' num2str(meanSTD,3) ',' num2str(meanCOV,3)  ',' num2str(meanTSNR,3)  ',' num2str(meanOriginalVariance,6) ',' num2str(meanHighPassVariance,6) ',' num2str(meanMotionVariance,6) ',' num2str(meanStructuredNoiseVariance,6) ',' num2str(meanBOLDVariance,6) ',' num2str(meanUnstructuredNoiseVariance,6) ',' num2str(meanTotalSharedVariance,6) ',' num2str(meanCNR,3) ',' num2str(meanOriginalMGTVariance,6) ',' num2str(meanHighPassMGTVariance,6) ',' num2str(meanPostMotionMGTVariance,6) ',' num2str(meanCleanedMGTVariance,6) ',' num2str(meanOriginalbetaMGT,3) ',' num2str(meanHighPassbetaMGT,3) ',' num2str(meanPostMotionbetaMGT,3) ',' num2str(meanCleanedbetaMGT,3) ',' num2str(meanHighPassVarianceRatio,3) ',' num2str(meanMotionVarianceRatio,3) ',' num2str(meanStructuredNoiseVarianceRatio,3) ',' num2str(meanBOLDVarianceRatio,3) ',' num2str(meanUnstructuredNoiseVarianceRatio,3) ',' num2str(meanOriginalMGTVarianceRatio,3) ',' num2str(meanHighPassMGTVarianceRatio,3) ',' num2str(meanMotionMGTRVarianceRatio,3) ',' num2str(meanCleanedMGTRVarianceRatio,3)];

unix([' echo ' statsI ' > ' inputdtseries '_stats.txt']);
unix([' echo ' statsII ' >> ' inputdtseries '_stats.txt']);
    
ciftisave(statscifti,[inputdtseries '_stats.dtseries.nii'],wbcommand);
VarianceNormalizationImage=statscifti;
VarianceNormalizationImage.cdata=sqrt(UnstructuredNoiseVariance);
ciftisavereset(VarianceNormalizationImage,[inputdtseries '_vn.dscalar.nii'],wbcommand);

end
function [MGTRtcs MGT betaMGT MGTVar] = MGTR(tcs)
    MGT = demean(mean(tcs,1))';
    betaMGT = pinv(MGT) * tcs';
    MGTRtcs = tcs - (MGT * betaMGT)';
    MGTVar = var(tcs,[],2) - var(MGTRtcs,[],2);
    betaMGT = betaMGT';
end
