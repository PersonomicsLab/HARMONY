function GSMovies(StudyFolder,Subject,ConcatName,fMRINames,fMRIResolution,TR,BiasMode,HP)

%Movie Window
LagIndices=round(40/0.72);
Lags=[-40-0.32:0.72:40+0.4];

%Movie Signal
GS=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR32k/' Subject '.' ConcatName '_GS_ts.32k_fs_LR.sdseries.nii'],'wb_command');

%Preliminaries
if strcmp(fMRINames,'NONE')
  %MR+FIX
  %NIFTI 
  nii=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' ConcatName '/' ConcatName '.nii.gz']);
  niiTCS=reshape(nii,size(nii,1)*size(nii,2)*size(nii,3),size(nii,4));
  niimask=(range(niiTCS')>0)';
  niiTCSmaskedconcat=niiTCS(niimask,:);

  if strcmp(BiasMode,'LegacyBias')
    niibias=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' ConcatName '/' ConcatName '_bias.nii.gz']);
    niirealbias=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' ConcatName '/' ConcatName '_real_bias.nii.gz']);
    niibias=reshape(niibias,size(nii,1)*size(nii,2)*size(nii,3),1);
    niirealbias=reshape(niirealbias,size(nii,1)*size(nii,2)*size(nii,3),1);
    niibiasmasked=niibias(niimask,:);
    niirealbiasmasked=niirealbias(niimask,:);
    niiTCSmaskedconcat=niiTCSmaskedconcat.*repmat(niibiasmasked./niirealbiasmasked,1,size(niiTCSmaskedconcat,2));
  end
  niiTCSmaskedconcat=demean(niiTCSmaskedconcat,2);
  
  %CIFTI
  ciiconcat=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' ConcatName '/' ConcatName '_Atlas_MSMAll.dtseries.nii'],'wb_command');
  if strcmp(BiasMode,'LegacyBias')
    biascii=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' ConcatName '/' ConcatName '_Atlas_MSMAll_bias.dscalar.nii'],'wb_command');
    realbiascii=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' ConcatName '/' ConcatName '_Atlas_MSMAll_real_bias.dscalar.nii'],'wb_command');
  end

  ciiconcat.cdata=ciiconcat.cdata.*repmat(biascii.cdata./realbiascii.cdata,1,size(ciiconcat.cdata,2));
  ciiconcat.cdata=demean(ciiconcat.cdata,2);
else
  %SR+FIX
  %NIFTI
  for i=1:length(fMRINames)
    nii=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '.nii.gz']);
    niiVN=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_hp' HP '_clean_rclean_vn.nii.gz']);
    niiTCS{i}=reshape(nii,size(nii,1)*size(nii,2)*size(nii,3),size(nii,4));
    niivn{i}=reshape(niiVN,size(nii,1)*size(nii,2)*size(nii,3),1);

    if strcmp(BiasMode,'LegacyBias')
      niiBias=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_bias.nii.gz']);
      niiRealBias=read_avw([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_real_bias.nii.gz']);    
      niibias{i}=reshape(niiBias,size(nii,1)*size(nii,2)*size(nii,3),1);
      niirealbias{i}=reshape(niiRealBias,size(nii,1)*size(nii,2)*size(nii,3),1);   
    end
  end
  
  niimask=((niivn{i}*0)+1);
  for i=1:length(fMRINames)
    niimask=[niimask (niivn{i}>0)];
  end
  niimask=min(niimask,[],2)>0;
  
  niiTCSmaskedconcat=[];
  VNsum=niivn{i}(niimask)*0;
  if strcmp(BiasMode,'LegacyBias')
    Biassum=niibias{i}(niimask)*0;
    RealBiassum=niirealbias{i}(niimask)*0;
  end
  for i=1:length(fMRINames)
    niiTCSmasked=niiTCS{i}(niimask,:);
    niivnmasked=niivn{i}(niimask);
    niiTCSmaskedconcat=[niiTCSmaskedconcat demean(niiTCSmasked,2)./repmat(niivnmasked,1,size(niiTCSmasked,2))];
    VNsum=VNsum+niivnmasked;
    if strcmp(BiasMode,'LegacyBias')
      niibiasmasked=niibias{i}(niimask);
      niirealbiasmasked=niirealbias{i}(niimask);
      Biassum=Biassum+niibiasmasked;
      RealBiassum=RealBiassum+niirealbiasmasked;    
    end
  end  
  
  VN=VNsum/length(fMRINames);

  if strcmp(BiasMode,'LegacyBias')
    Bias=Biassum/length(fMRINames);
    RealBias=RealBiassum/length(fMRINames);  
    niiTCSmaskedconcat=niiTCSmaskedconcat.*repmat(VN.*Bias./RealBias,1,size(niiTCSmaskedconcat,2));
  elseif strcmp(BiasMode,'NewBias')
    niiTCSmaskedconcat=niiTCSmaskedconcat.*repmat(VN,1,size(niiTCSmaskedconcat,2));
  end
    
  %CIFTI
  for i=1:length(fMRINames)
    cii{i}=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_Atlas_MSMAll.dtseries.nii'],'wb_command');
    ciivn{i}=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_Atlas_MSMAll_hp' HP '_clean_rclean_vn.dscalar.nii'],'wb_command');
    if strcmp(BiasMode,'LegacyBias')
      ciibias{i}=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_Atlas_MSMAll_bias.dscalar.nii'],'wb_command');
      ciirealbias{i}=ciftiopen([StudyFolder '/' Subject '/MNINonLinear/Results/' fMRINames{i} '/' fMRINames{i} '_Atlas_MSMAll_real_bias.dscalar.nii'],'wb_command');
    end
  end
  
  ciiconcat=cii{i};
  ciiconcat.cdata=[];
  VNsum=ciivn{i}.cdata*0;
  if strcmp(BiasMode,'LegacyBias')
    Biassum=ciibias{i}.cdata*0;
    RealBiassum=ciirealbias{i}.cdata*0;
  end
  for i=1:length(fMRINames)
    ciiconcat.cdata=[ciiconcat.cdata demean(cii{i}.cdata,2)./repmat(ciivn{i}.cdata,1,size(cii{i}.cdata,2))];
    VNsum=VNsum+ciivn{i}.cdata;
    if strcmp(BiasMode,'LegacyBias')
      Biassum=Biassum+ciibias{i}.cdata;
      RealBiassum=RealBiassum+ciirealbias{i}.cdata;
    end
  end  
  
  VN=VNsum/length(fMRINames);
  if strcmp(BiasMode,'LegacyBias')
    Bias=Biassum/length(fMRINames);
    RealBias=RealBiassum/length(fMRINames);
    ciiconcat.cdata=ciiconcat.cdata.*repmat(VN.*Bias./RealBias,1,size(ciiconcat.cdata,2));
  elseif strcmp(BiasMode,'NewBias')
    ciiconcat.cdata=ciiconcat.cdata.*repmat(VN,1,size(ciiconcat.cdata,2));
  end 
  
  niiTCS=niiTCS{i};
end

%NIFTI
for i=1:size(niiTCSmaskedconcat,1)
[acor(:,i) lag(:,i)] = xcorr(niiTCSmaskedconcat(i,:)',GS.cdata(1,:)','none',LagIndices);
end
newniiTCS=single(zeros(size(niiTCS,1),length(Lags)));
newniiTCS(niimask,:)=acor';
newnii=reshape(newniiTCS,size(nii,1),size(nii,2),size(nii,3),length(Lags));
save_avw(newnii,[StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR32k/' Subject '.' ConcatName '_GSMovie.nii.gz'],'f',[str2num(fMRIResolution) str2num(fMRIResolution) str2num(fMRIResolution) str2num(TR)]);
unix(['fslcpgeom ' StudyFolder '/' Subject '/MNINonLinear/ROIs/Atlas_ROIs.' fMRIResolution '.nii.gz ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR32k/' Subject '.' ConcatName '_GSMovie.nii.gz -d']);

%CIFTI
clear acor
for i=1:size(ciiconcat.cdata,1)
[acor(:,i) lag(:,i)] = xcorr(ciiconcat.cdata(i,:)',GS.cdata(1,:)','none',LagIndices);
end
newcii=ciiconcat;
newcii.cdata=acor';
newcii.diminfo{1,2}.length=size(newcii.cdata,2);
ciftisave(newcii,[StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR32k/' Subject '.' ConcatName '_GSMovie.dtseries.nii'],'wb_command');

end
