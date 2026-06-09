function [ output_args ] = TemporalICA(sICAtcs,sICAvolmaps,sICAmaps,sICANoise,TR,wbcommand,OutputFolder,ComputeICA)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

iterations=100;
nlfunc='pow3';
nlfunc='tanh';

sICAtcs=load(sICAtcs);
sICAvolmaps=ciftiopen(sICAvolmaps,wbcommand);
sICAmaps=ciftiopen(sICAmaps,wbcommand);
sICANoise=load(sICANoise);
sICASignal=setdiff([1:1:size(sICAtcs,2)],sICANoise);

if strcmp(ComputeICA,'YES');
dim=length(sICASignal)+1;

c=0;
R=[];
while c<10
    c=0;
    dim=dim-1;
    if dim==1
        dim=length(sICASignal);
    end
    X=sICAtcs(:,sICASignal)';
    for i=1:20
        A = [];
        W = [];
        N=size(X,2);
        index=round(rand(N,1)*N+.5);
        X=X(:,index);
        disp(['trying with ' num2str(dim) ' temporal components']);
        [icasig, A, W] = fastica(X,'approach','symm','g',nlfunc,'lastEig',length(sICASignal),'numOfIC',dim,'displayMode','off','maxNumIterations',250);
        if ~isempty(A)
           c=c+1;
        end
    end
    if c>=10
        disp(['running with ' num2str(dim) ' temporal components']);
        [iq, A, W, S, sR]=icasso(sICAtcs(:,sICASignal)',iterations,'approach','symm','g',nlfunc,'lastEig',length(sICASignal),'numOfIC',dim,'maxNumIterations',1000,'vis','off');
        r=corrcoef(A);
        CLIM=[-1 1];
        figure; imagesc(r,CLIM);
        %R=[R;mean(mean(abs(r(triu(ones(size(r)),1)==1))))];
        %R=[R;max(max(abs(r(triu(ones(size(r)),1)==1))))];
        R=[R;prctile(abs(r(triu(ones(size(r)),1)==1)),95)];
        if R(end) > 0.5
        %two=1+1;
            disp(['mixing matrix too correlated ' num2str(R(end)) ', retrying with fewer components']);
            c=0;
        end
    end
end


%[iq, A, W, S, sR]=icasso(sICAtcs(:,sICASignal)',iterations,'approach','symm','g',nlfunc,'lastEig',length(sICASignal),'numOfIC',dim,'maxNumIterations',1000,'vis','off');
%[iq, A, W, S, sR]=icasso(sICAtcs(:,sICASignal)',iterations,'approach','symm','g',nlfunc,'lastEig',length(sICASignal),'numOfIC',dim,'maxNumIterations',1000);

disp([num2str(dim) ' temporal components successful']);


%A=spatial ica x temporal ica
%W=temporal ica x spatial ica

%R=sR.cluster.index.R(~isnan(sR.cluster.index.R));
%icasig = W * sICAtcs(:,sICASignal)';
icasig=S;
%icasig = icasig .* repmat(STDs,size(icasig,2),1)';


%Reorder the data, %Make positive the data
tICAtcs=icasig'; %time X temporal ica
tICAmix=A;

tICAvolmaps=sICAvolmaps;
tICAvolmaps.cdata=sICAvolmaps.cdata(:,sICASignal)*tICAmix; %space X temporal ica

tICAmaps=sICAmaps;
tICAmaps.cdata=sICAmaps.cdata(:,sICASignal)*tICAmix; %space X temporal ica


%pos=max(tICAmaps.cdata)>abs(min(tICAmaps.cdata));
%neg=max(tICAmaps.cdata)<abs(min(tICAmaps.cdata));
pos=max(tICAvolmaps.cdata)>abs(min(tICAvolmaps.cdata));
neg=max(tICAvolmaps.cdata)<abs(min(tICAvolmaps.cdata));
%pos=max(max(max(tICAvolmaps)))>abs(min(min(min(tICAvolmaps))));
%neg=max(max(max(tICAvolmaps)))<abs(min(min(min(tICAvolmaps))));
%all=squeeze(pos+neg*-1)';
all=pos+neg*-1;


tICAmix=tICAmix.*repmat(sign(all),size(tICAmix,1),1);
tICAtcs=tICAtcs.*repmat(sign(all),size(tICAtcs,1),1);
tICAvolmaps.cdata=tICAvolmaps.cdata.*repmat(sign(all),size(tICAvolmaps.cdata,1),1);
tICAmaps.cdata=tICAmaps.cdata.*repmat(sign(all),size(tICAmaps.cdata,1),1);

[SSTDs Is]=sort(std(tICAvolmaps.cdata,[],1),'descend');

tICAtcs(:,[1:1:length(Is)])=single(tICAtcs(:,Is));  
tICAmix(:,[1:1:length(Is)])=single(tICAmix(:,Is));
tICAvolmaps.cdata(:,[1:1:length(Is)])=single(tICAvolmaps.cdata(:,Is));   
tICAmaps.cdata(:,[1:1:length(Is)])=single(tICAmaps.cdata(:,Is));

ts.Nnodes = dim;
ts.Nsubjects = 1;
ts.NtimepointsPerSubject = length(sICAtcs);
ts.ts = tICAtcs;
tICAspectra=nets_spectra_sp(ts);

ciftisavereset(tICAmaps,[OutputFolder '/melodic_oIC.dscalar.nii'],wbcommand);
ciftisavereset(tICAvolmaps,[OutputFolder '/melodic_oIC_vol.dscalar.nii'],wbcommand);
dlmwrite([OutputFolder '/melodic_mix'],tICAmix,'\t');
dlmwrite([OutputFolder '/melodic_tcs'],tICAtcs,'\t');
dlmwrite([OutputFolder '/melodic_FTtcs'],tICAspectra,'\t');

sICARecondtseries=(sICAtcs(:,sICASignal)*sICAmaps.cdata(:,sICASignal)')';
MGT=mean(sICARecondtseries)';
dlmwrite([OutputFolder '/MGT.txt'],MGT,'\t');

else
    tICAtcs=load([OutputFolder '/melodic_tcs']);
    MGT=load([OutputFolder '/MGT.txt']);
    dim=size(tICAtcs,2);
end

r=corrcoef([MGT tICAtcs]);

ComponentList=[OutputFolder '/Components.txt'];

for i=1:dim
    unix(['echo ' num2str(i) ': ' num2str(r(1,i+1)) ' >> ' ComponentList]);
end

two=1+1;
%Classify global components

end

