function tICA_Clean(TCSInName,TCSOutName,VolTCSInName,VolTCSOutName,tICAtcsName,NoisetICAName,wbcommand)

tICAtcs=load(tICAtcsName);
NoisetICA=load(NoisetICAName);

if ~strcmp(TCSInName,'NONE');
  TCSIn=ciftiopen(TCSInName,wbcommand);
  TCSMean=mean(TCSIn.cdata,2);
  TCS=demean(TCSIn.cdata,2);
  clear TCSIn;
  betatICA=pinv(tICAtcs)*TCS';
  TCSClean=TCS-(tICAtcs(:,NoisetICA)*betatICA(NoisetICA,:))';
  clear TCS;
  TCSOut=TCSClean+repmat(TCSMean,1,size(TCSClean,2));
  clear TCSClean;
  ciftisave(TCSOut,TCSOutName,wbcommand);
end

if ~strcmp(VolTCSInName,'NONE');
  cts=read_avw(VolTCSInName); ctsX=size(cts,1); ctsY=size(cts,2); ctsZ=size(cts,3); ctsT=size(cts,4); VolTCSIn=reshape(cts,ctsX*ctsY*ctsZ,ctsT); clear cts;
  VolTCSMean=mean(VolTCSIn,2);
  VolTCS=demean(VolTCSIn,2);
  clear VolTCSIn;
  VolbetatICA=pinv(tICAtcs)*VolTCS';
  VolTCSClean=VolTCS-(tICAtcs(:,NoisetICA)*VolbetatICA(NoisetICA,:))';
  clear VolTCS;
  VolTCSOut=VolTCSClean+repmat(VolTCSMean,1,size(VolTCSClean,2));
  clear VolTCSClean;
  save_avw(reshape(VolTCSOut,ctsX,ctsY,ctsZ,ctsT),VolTCSOutName,'f',[1 1 1 1]); unix(['fslcpgeom ' VolTCSInName ' ' VolTCSOutName]);
end

end

