function ICAplusFIXdenoising(motionparameters,hp,TR,ICAs,noiselist,wbcommand,inputdtseries,inputnifti)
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
  %if hp==0
    %BO.cdata=detrend(BO.cdata')';
  %end
  %if hp>0
    %BOdimX=size(BO.cdata,1);  BOdimZnew=ceil(BOdimX/100);  BOdimT=size(BO.cdata,2);
    %save_avw(reshape([BO.cdata ; zeros(100*BOdimZnew-BOdimX,BOdimT)],10,10,BOdimZnew,BOdimT),[inputdtseries '_fakeNIFTI'],'f',[1 1 1 TR]);
    %system(sprintf(['fslmaths ' inputdtseries '_fakeNIFTI -bptf %f -1 ' inputdtseries '_fakeNIFTI'],0.5*hp/TR));
    %grot=reshape(read_avw([inputdtseries '_fakeNIFTI']),100*BOdimZnew,BOdimT);  BO.cdata=grot(1:BOdimX,:);  clear grot;
    %unix(['rm ' inputdtseries '_fakeNIFTI.nii.gz']);
    %ciftisave(BO,[inputdtseries '_hp' hp '.dtseries.nii'],WBC);
  %end
%end

%%%%  read NIFTI version of the data
cts=read_avw(inputnifti);
ctsX=size(cts,1); ctsY=size(cts,2); ctsZ=size(cts,3); ctsT=size(cts,4); 
cts=reshape(cts,ctsX*ctsY*ctsZ,ctsT)';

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
    dlmwrite([motionparameters '_Volterra24_hp2000.txt'],confounds, 'delimiter', ' ');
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
    dlmwrite([ICAs '_mr'],ICA, 'delimiter', ' ');
    cts = cts - (confounds * (pinv(confounds) * cts));
    save_avw(reshape(cts',ctsX,ctsY,ctsZ,ctsT),[inputnifti '_mr'],'f',[1 1 1 1]);
    unix(['fslcpgeom ' inputnifti ' ' inputnifti '_mr']);
%    if DObrainord == 1
      OriginalVariance=std(BO.cdata,[],2);
      ICAs = ICA;
      noise = DDremove;
      total = [1:1:size(ICA,2)];
      signal = total(~ismember(total,noise));
      BO.cdata = BO.cdata - (confounds * (pinv(confounds) * BO.cdata'))';
      ciftisave(BO,[inputdtseries '_mr.dtseries.nii'],WBC);
      cifti = BO;

%    end
%  end
  betaICA = pinv(ICA) * cts;                              % beta for ICA (good *and* bad)
  cts = cts - (ICA(:,DDremove) * betaICA(DDremove,:));    % cleanup
save_avw(reshape(cts',ctsX,ctsY,ctsZ,ctsT),[inputnifti '_mr_clean'],'f',[1 1 1 1]);
unix(['fslcpgeom ' inputnifti ' ' inputnifti '_mr_clean']);
 
%  if DObrainord == 1
    betaICA = pinv(ICA) * BO.cdata';                                   % beta for ICA (good *and* bad)
    BO.cdata = BO.cdata - (ICA(:,DDremove) * betaICA(DDremove,:))';    % cleanup
    ciftisave(BO,[inputdtseries '_mr_clean.dtseries.nii'],WBC);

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


betaICA = pinv(ICAs) * cifti.cdata';
TotalVariance = std(cifti.cdata,[],2);
MotionVariance = OriginalVariance - TotalVariance;
GaussianNoiseVariance = std(cifti.cdata - (ICAs * betaICA)',[],2);
StructuredNoiseVariance = (std(cifti.cdata - (ICAs(:,signal) * betaICA(signal,:))',[],2)) - GaussianNoiseVariance;
BOLDSignalVariance = (std(cifti.cdata - (ICAs(:,noise) * betaICA(noise,:))',[],2)) - GaussianNoiseVariance;

TotalUnsharedVariance = GaussianNoiseVariance + StructuredNoiseVariance + BOLDSignalVariance + MotionVariance;
TotalSharedVariance = OriginalVariance - TotalUnsharedVariance;


MEAN = mean(cifti.cdata,2);
STD = OriginalVariance;
COV = GaussianNoiseVariance ./ MEAN;
COV(isnan(COV)) = 0; 
TSNR = MEAN ./ GaussianNoiseVariance;
TSNR(isnan(TSNR)) = 0;

statscifti = cifti;
statscifti.cdata = [MEAN STD COV TSNR GaussianNoiseVariance StructuredNoiseVariance BOLDSignalVariance MotionVariance TotalUnsharedVariance TotalSharedVariance];


meanMEAN = mean(MEAN);
meanSTD = mean(STD);
meanCOV = mean(COV); 
meanTSNR = mean(TSNR);

meanOriginalVariance = mean(OriginalVariance);
meanMotionVariance = mean(MotionVariance);
meanTotalVariance = mean(TotalVariance);
meanGaussianNoiseVariance = mean(GaussianNoiseVariance);
meanStructuredNoiseVariance = mean(StructuredNoiseVariance);
meanBOLDSignalVariance = mean(BOLDSignalVariance);
meanTotalUnsharedVariance = mean(TotalUnsharedVariance); 
meanTotalSharedVariance = mean(TotalSharedVariance);

stats = [inputdtseries ',' num2str(length(signal)) ',' num2str(length(noise)) ',' num2str(length(signal)+length(noise)) ',' num2str(meanMEAN,3) ',' num2str(meanSTD,3) ',' num2str(meanCOV,3)  ',' num2str(meanTSNR,3)  ',' num2str(meanOriginalVariance,3) ',' num2str(meanMotionVariance,3) ',' num2str(meanTotalVariance,3) ',' num2str(meanGaussianNoiseVariance,3) ',' num2str(meanStructuredNoiseVariance,3) ',' num2str(meanBOLDSignalVariance,3) ',' num2str(meanTotalUnsharedVariance,3) ',' num2str(meanTotalSharedVariance,3)];

unix([' echo ' stats ' > ' inputdtseries '_stats.txt']);
    
ciftisave(statscifti,[inputdtseries '_stats.dtseries.nii'],wbcommand);

end