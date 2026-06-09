function SSfMRIConcat(InputBaseNames,OutputBaseName,Detrend,VBA,wbcommand)

fid = fopen(InputBaseNames);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};

for i=1:length(txtfileArray)
  cii=ciftiopen([txtfileArray{i,1} '.dtseries.nii'],wbcommand);
  NGO=length(cii.cdata);
  NTPS(i)=size(cii.cdata,2);
  new_cii=cii;
  if strcmp(VBA,'yes');
    Mask(:,i)=single(std(cii.cdata,[],2)>0); 
    new_cii.cdata=Mask(:,i);
    ciftisavereset(new_cii,[txtfileArray{i,1} '_vol_mask.dscalar.nii'],wbcommand);
    NDist=2;
  else
    NDist=3;
    %NDist=1; %Reqd for MR+FIX deconcat tcs
  end
  Mean(:,i)=mean(cii.cdata,2);
  new_cii.cdata=Mean(:,i);
  ciftisavereset(new_cii,[txtfileArray{i,1} '_mean.dscalar.nii'],wbcommand); 
  if strcmp(Detrend,'yes')
    cii.cdata=detrend(cii.cdata')';
  end
  Out=icaDim(cii.cdata,0,1,2,NDist);
  VN(:,i)=Out.noise_unst_std;
  new_cii.cdata=VN(:,i);
  ciftisavereset(new_cii,[txtfileArray{i,1} '_vn.dscalar.nii'],wbcommand);
  TCS{i}=(cii.cdata-repmat(Mean(:,i),1,NTPS(i)))./repmat(max(VN(:,1),0.001),1,NTPS(i));
  clear cii
end

Mean=mean(Mean,2);
new_cii.cdata=Mean;
ciftisavereset(new_cii,[OutputBaseName '_mean.dscalar.nii'],wbcommand);
VN=mean(VN,2);
new_cii.cdata=VN;
ciftisavereset(new_cii,[OutputBaseName '_vn.dscalar.nii'],wbcommand);

if strcmp(VBA,'yes');
  Mask=mean(Mask,2);
  new_cii.cdata=Mask;
  ciftisavereset(new_cii,[OutputBaseName '_vol_mask.dscalar.nii'],wbcommand);
end

new_cii.cdata=single(zeros(NGO,sum(NTPS)));

Total=1;
for i=1:length(txtfileArray)
  new_cii.cdata(1:NGO,Total:Total+NTPS(i)-1)=TCS{i};
  Total=Total+NTPS(i);
end

clear TCS;

new_cii.cdata=new_cii.cdata.*repmat(max(VN,0.001),1,sum(NTPS));

ciftisavereset(new_cii,[OutputBaseName '.dtseries.nii'],wbcommand);


