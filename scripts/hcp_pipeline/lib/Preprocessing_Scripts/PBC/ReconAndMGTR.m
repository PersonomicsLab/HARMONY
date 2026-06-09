function [ output_args ] = ReconAndMGTR(PCASeriesName,OutputPCASeriesName,MGTR,DeMean,Recon,RollOff,ICAdim,ICAFolder,wbcommand,CleanUp,VN,PCA,ISMIGP,nTPsForSpectra,BCName)

PCASeries = ciftiopen([PCASeriesName '.dtseries.nii'],wbcommand);
OutputPCASeries = PCASeries;

proc='';

if strcmp(VN,'YES')
    vn=ciftiopen([PCASeriesName '_vn.dscalar.nii'],wbcommand);
    PCASeries.cdata=PCASeries.cdata./repmat(max(vn.cdata,0.001),1,size(PCASeries.cdata,2));
    proc='_vn';
end

if ~strcmp(CleanUp,'NONE')
    DDremove=load([CleanUp '/Noise.txt']);
    ICA=normalise(load([CleanUp '/melodic_mix']));
    betaICA = pinv(ICA) * PCASeries.cdata';                                   % beta for ICA (good *and* bad)
    PCASeries.cdata = PCASeries.cdata - (ICA(:,DDremove) * betaICA(DDremove,:))';    % cleanup
    proc=[proc '_clean'];
else
    DDremove=0;
end

if strcmp(PCA,'YES')
    if strcmp(ISMIGP,'YES')
        %STD=std(PCASeries.cdata,[],2);
        grot=demean(double(PCASeries.cdata)'); 
        [u,EigS,v]=nets_svds(grot,0);
        DOF=sum(max(EigS)>(std(max(EigS))*0.1));
        W=grot; clear grot;
        %[uu,dd]=eigs(W*W',DOF); %Convert Eigs method to SVD method
        %x = W;
        %u = uu;
        %s = sqrt(abs(dd));
        %v = x' * (u * diag((1./diag(s)))); 
        %EigS=diag(s);
        [uu,dd]=eigs(W*W',DOF);  W=uu'*W; %clear uu dd;
        PCASeries.cdata=single(W');
        EigS=sqrt(sum(PCASeries.cdata.^2))';
        proc=[proc '_PCA'];
        dlmwrite([PCASeriesName proc '_DOF.txt'],DOF);
    else
        %STD=std(PCASeries.cdata,[],2);
        grot=demean(double(PCASeries.cdata)'); 
        [u,EigS,v]=nets_svds(grot,0);
        DOF=sum(max(EigS)>(std(max(EigS))*0.1));
        [u,EigS,v]=nets_svds(grot,DOF);
        EigS=diag(EigS);
        proc=[proc '_PCA'];
        dlmwrite([PCASeriesName proc '_DOF.txt'],DOF);
    end
end

if strcmp(Recon,'YES')
    SpatialMaps = ciftiopen([ICAFolder '/melodic_oIC.dscalar.nii'],wbcommand);
    Timeseries = load([ICAFolder '/melodic_mix']);
    OutputPCASeries.cdata=(Timeseries * SpatialMaps.cdata')';
elseif strcmp(RollOff,'YES')
    if strcmp(ISMIGP,'YES')
        if ICAdim > 0
            i=size(PCASeries.cdata,2);
            id=ICAdim;      % the "width" of the rolloff (too small throws away too much; too high will result in RoF coming back)
            grot=[1:i]'; grot=(0.2+0.8*exp(-(grot/id).^2)).*(1-(0.5*grot/i)).^4; %figure;plot(grot);  % the rolloff function
            OutputPCASeries.cdata=PCASeries.cdata.*repmat(grot',length(PCASeries.cdata),1);
        else
            %vn=PCASeries;
            %vn.cdata=(mean(PCASeries.cdata,2)*0)+1;
            %for j=1:10
            
            EigS=sqrt(sum(PCASeries.cdata.^2))';% get sqrt(eigenvalues)
            EigD=EigS.^2; EigD=EigD/max(EigD);    %get normalised eigenvalues
            EigDn1=round(length(EigD)*0.6);
            EigDn2=round(length(EigD)*0.8);
            g1=10000; g3=100000;                  % golden search for best-fitting spatial-DoF
            for i=1:20
                g2=(g1+g3)/2;
                EigNull=iFeta([0:0.0001:5],round(1.05*length(EigD)),g2)';
                EigNull=EigNull*sum(EigD(EigDn2:EigDn2+10))/sum(EigNull(EigDn2:EigDn2+10));
                grot=EigD(1:EigDn1)-EigNull(1:EigDn1);
                if min(grot)<0
                    g1=g2;  
                else
                    g3=g2;
                end
                    [i g1 g2 g3]
            end
            EigDc=EigD-EigNull(1:length(EigD));  % subtract null eigenspectrum
            grot=smooth(EigDc(50:end),50,'loess'); i=min(find(abs(grot)<1e-5))+50-10;
            EigDc(i:end)= (1-(1:(1+length(EigDc)-i))/(1+length(EigDc)-i)).^2*grot(i-50);
            figure;
            subplot(1,3,1); hold off; plot(EigNull); hold on; plot(EigD,'g'); plot(EigDc,'r'); hold off;
            EigSc=sqrt(abs(EigDc)); EigScn=(EigSc>0).*EigSc./(EigS/EigS(1));  % get correction factors
            subplot(1,3,2); plot([EigScn  EigSc ]);
            subplot(1,3,3); plot([ EigS EigS.*EigScn]);
            
            %grot=diag(EigS.*sqrt(EigScn));
            %OutputPCASeries.cdata=(u*grot*v')'; %Reconstruct original timeseries with unstructured noise deweighting
            %OutputPCASeries.cdata=(OutputPCASeries.cdata./repmat(std(OutputPCASeries.cdata,[],2),1,size(OutputPCASeries.cdata,2))).*repmat(STD,1,size(OutputPCASeries.cdata,2));

            grot=EigScn;
            OutputPCASeries.cdata=PCASeries.cdata.*repmat(grot',length(PCASeries.cdata),1);
            
            VN=PCASeries;
            VN.cdata=sqrt(var(PCASeries.cdata,[],2)-var(OutputPCASeries.cdata,[],2));
            %VN.cdata=sqrt(var((PCASeries.cdata-OutputPCASeries.cdata),[],2)); %Empirically Doesn't Work As Well for ICA when covariance is excluded
            ciftisavereset(VN,[PCASeriesName proc '_vn.dscalar.nii'],wbcommand); 
            %ciftisavereset(VN,[PCASeriesName proc '_vn' num2str(j) '.dscalar.nii'],wbcommand); 
            
            %vn.cdata=vn.cdata.*VN.cdata;
            %PCASeries.cdata=PCASeries.cdata./repmat(max(VN.cdata,0.001),1,size(PCASeries.cdata,2));
            %grot=demean(double(PCASeries.cdata)'); 
            %[u,EigS,v]=nets_svds(grot,0);
            %DOF=sum(max(EigS)>(std(max(EigS))*0.1));
            %W=grot; clear grot;
            %[uu,dd]=eigs(W*W',DOF);  W=uu'*W; clear uu;
            %PCASeries.cdata=single(W');
            %end
            %ciftisavereset(vn,[PCASeriesName proc '_vnall.dscalar.nii'],wbcommand); 
            
            proc=[proc '_ROW'];
            
            %proc=[proc '_ROW_recon'];
        end
        %if nTPsForSpectra > 0
        %   NODEts=OutputPCASeries.cdata';
        %   if ~strcmp(BCName,'NONE')
        %       Origproc=proc;
        %       proc=[proc '_BC'];
        %       BC=ciftiopen(BCName,wbcommand);
        %       NODEts=((NODEts'./repmat(BC.cdata,1,size(OutputPCASeries.cdata,2)))*100)';
        %   end
        %   ts.Nnodes=size(NODEts,2);
        %   ts.Nsubjects=size(NODEts,1)./nTPsForSpectra;
        %   ts.ts=NODEts;
        %   ts.NtimepointsPerSubject=nTPsForSpectra;
        %   [ts_spectra] = nets_spectra_mp(ts);
        %   OutputSpectra=PCASeries;
        %   OutputSpectra.cdata=ts_spectra';
        %   ciftisavereset(OutputSpectra,[PCASeriesName proc '_spectra.dtseries.nii'],wbcommand); 
        %   proc=Origproc;
        %end
    else
        EigD=EigS.^2; EigD=EigD/max(EigD);    %get normalised eigenvalues from above
        EigDn1=round(length(EigD)*0.6);
        EigDn2=round(length(EigD)*0.8);
        g1=10000; g3=100000;                  % golden search for best-fitting spatial-DoF
        for i=1:20
            g2=(g1+g3)/2;
            EigNull=iFeta([0:0.0001:5],round(1.05*length(EigD)),g2)';
            EigNull=EigNull*sum(EigD(EigDn2:EigDn2+10))/sum(EigNull(EigDn2:EigDn2+10));
            grot=EigD(1:EigDn1)-EigNull(1:EigDn1);
            if min(grot)<0
                g1=g2;  
            else
                g3=g2;
            end
                [i g1 g2 g3]
        end
        EigDc=EigD-EigNull(1:length(EigD));  % subtract null eigenspectrum
        grot=smooth(EigDc(50:end),50,'loess'); i=min(find(abs(grot)<1e-5))+50-10;
        EigDc(i:end)= (1-(1:(1+length(EigDc)-i))/(1+length(EigDc)-i)).^2*grot(i-50);
        figure;
        subplot(1,3,1); hold off; plot(EigNull); hold on; plot(EigD,'g'); plot(EigDc,'r'); hold off;
        EigSc=sqrt(abs(EigDc)); EigScn=(EigSc>0).*EigSc./(EigS/EigS(1));  % get correction factors
        subplot(1,3,2); plot([EigScn  EigSc ]);
        subplot(1,3,3); plot([ EigS EigS.*EigScn]);
        grot=diag(EigS.*sqrt(EigScn));
        OutputPCASeries.cdata=(u*grot*v')'; %Reconstruct original timeseries with unstructured noise deweighting
        %OutputPCASeries.cdata=(OutputPCASeries.cdata./repmat(std(OutputPCASeries.cdata,[],2),1,size(OutputPCASeries.cdata,2))).*repmat(STD,1,size(OutputPCASeries.cdata,2));
        proc=[proc '_ROW_recon'];
        %Save Timeseries Spectra if Desired
        if nTPsForSpectra > 0
           NODEts=OutputPCASeries.cdata';
           if ~strcmp(BCName,'NONE')
               Origproc=proc;
               proc=[proc '_BC'];
               BC=ciftiopen(BCName,wbcommand);
               NODEts=((NODEts'./repmat(BC.cdata,1,size(OutputPCASeries.cdata,2)))*100)';
           end
           ts.Nnodes=size(NODEts,2);
           ts.Nsubjects=size(NODEts,1)./nTPsForSpectra;
           ts.ts=NODEts;
           ts.NtimepointsPerSubject=nTPsForSpectra;
           [ts_spectra] = nets_spectra_mp(ts);
           OutputSpectra=PCASeries;
           OutputSpectra.cdata=ts_spectra';
           ciftisavereset(OutputSpectra,[PCASeriesName proc '_spectra.dtseries.nii'],wbcommand); 
           if ~strcmp(BCName,'NONE')
               proc=Origproc;
           end
        end   
    end
else
    OutputPCASeries.cdata=PCASeries.cdata;
end

if ~strcmp(BCName,'NONE')
   proc=[proc '_BC'];
   BC=ciftiopen(BCName,wbcommand);
   OutputPCASeries.cdata=(OutputPCASeries.cdata./repmat(BC.cdata,1,size(OutputPCASeries.cdata,2)))*100;
end

if strcmp(DeMean,'YES')
    proc=[proc '_demean'];
    OutputPCASeries.cdata=demean(OutputPCASeries.cdata);
end

MGTVar=PCASeries;
MGTStd=PCASeries;
betaMGTcii=PCASeries;
tcs=OutputPCASeries.cdata;
if strcmp(MGTR,'VN')
    normtcs=tcs./repmat(std(tcs,[],2),1,size(tcs,2));
    MGT = demean(mean(normtcs,1))';
    dlmwrite([PCASeriesName proc '_MGT.txt'],MGT);
    betaMGT = pinv(MGT) * tcs';
    MGTRtcs = tcs - (MGT * betaMGT)';
    MGTVarRemoved = var((tcs - MGTRtcs),[],2);        
else
    MGT = demean(mean(tcs,1))';
    dlmwrite([PCASeriesName proc '_MGT.txt'],MGT);
    betaMGT = pinv(MGT) * tcs';
    MGTRtcs = tcs - (MGT * betaMGT)';
    MGTVarRemoved = var((tcs - MGTRtcs),[],2);
end
MGTVar.cdata=MGTVarRemoved;
MGTStd.cdata = sqrt(MGTVar.cdata);
betaMGTcii.cdata = betaMGT';

if ~strcmp(MGTR,'NO')
    if strcmp(MGTR,'VN')
        proc=[proc '_MGTRVN'];
    else
        proc=[proc '_MGTR'];
    end
    OutputPCASeries.cdata=MGTRtcs;
end

ciftisavereset(MGTVar,[PCASeriesName proc '_mgtrvar.dscalar.nii'],wbcommand); 
ciftisavereset(MGTStd,[PCASeriesName proc '_mgtrstd.dscalar.nii'],wbcommand); 
ciftisavereset(betaMGTcii,[PCASeriesName proc '_mgtrbeta.dscalar.nii'],wbcommand);

STD=OutputPCASeries;
STD.cdata=std(OutputPCASeries.cdata,[],2);

ciftisavereset(STD,[OutputPCASeriesName '_std.dscalar.nii'],wbcommand); 
ciftisave(OutputPCASeries,[OutputPCASeriesName '.dtseries.nii'],wbcommand); 


end


