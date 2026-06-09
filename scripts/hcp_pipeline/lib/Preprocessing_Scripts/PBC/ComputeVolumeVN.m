function [ output_args ] = ComputeVolumeVN(cleandtseries,dirtydtseries,ICAtcs,ICANoise,BadBiasField,RealBiasField,OutputVN,OutputStats,wbcommand,Motion,Physio,OutputBetas,StatsFlag,PreConcat)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
NumPhysioEVs=14;

cleandtseries=ciftiopen(cleandtseries,wbcommand);
BadBiasField=ciftiopen(BadBiasField,wbcommand);
RealBiasField=ciftiopen(RealBiasField,wbcommand);

VN=cleandtseries;
ICAtcs=normalise(load(ICAtcs));
ICANoise=load(ICANoise);
ICASignal=setdiff([1:1:size(ICAtcs,2)],ICANoise);

betaICA=pinv(ICAtcs(:,ICASignal))*cleandtseries.cdata';
unstructurednoiseTCS=cleandtseries.cdata - (ICAtcs(:,ICASignal)*betaICA)'; %Regress out the signal only because noise has already been regressed out
VN.cdata=max(sqrt(var(unstructurednoiseTCS,[],2)),0.001);
ciftisavereset(VN,OutputVN,wbcommand);

if strcmp(StatsFlag,'YES')
    dirtydtseries=ciftiopen(dirtydtseries,wbcommand);

    Stats=VN;

    BC=BadBiasField.cdata./RealBiasField.cdata;

    [dirtyMGTRtcs,dirtyMGT,dirtyMGTbeta,dirtyMGTVar,dirtyMGTrsq] = MGTR(dirtydtseries.cdata);

    Stats.cdata=[dirtyMGTbeta.*BC dirtyMGTVar.*BC];

    [cleanMGTRtcs,cleanMGT,cleanMGTbeta,cleanMGTVar,cleanMGTrsq] = MGTR(cleandtseries.cdata);

    Stats.cdata=[Stats.cdata cleanMGTbeta.*BC cleanMGTVar.*BC];

    BOLDVar = var((ICAtcs(:,ICASignal)*betaICA)',[],2);

    Stats.cdata=[Stats.cdata BOLDVar.*BC cleanMGTVar./BOLDVar dirtyMGTVar./BOLDVar];

    ciftisavereset(Stats,OutputStats,wbcommand);

    OrigTCS=dirtydtseries.cdata;

    if strcmp(PreConcat,'YES')
        Motiontc=normalise(load(Motion));    
    else
        Motiontc=load(Motion);
        Motiontc=Motiontc(:,1:6);
        Motiontc=normalise([Motiontc [zeros(1,size(Motiontc,2)); Motiontc(2:end,:)-Motiontc(1:end-1,:)] ]);
        Motiontc=normalise([Motiontc Motiontc.*Motiontc]);
    end
    
    if strcmp(PreConcat,'YES')
        fid = fopen([Physio '.txt']);
        txtfileArray = textscan(fid,'%s');
        txtfileArray = txtfileArray{1,1};
        PhysiotcOrig=normalise(reshape(read_avw(txtfileArray{1,1}),NumPhysioEVs,length(ICAtcs))');
        PhysioMask=reshape(read_avw(txtfileArray{2,1}),1,length(ICAtcs))';
        if sum(PhysioMask) == 0
            PhysiotcOrig=0; 
        end
    else
        if exist(Physio,'file') == 2
            PhysiotcOrig=normalise(load(Physio));
            if length(PhysiotcOrig) == length(ICAtcs)
                PhysiotcOrig=PhysiotcOrig;
            else
                PhysiotcOrig=0;
            end
        else
            PhysiotcOrig=0;
        end
    end

    betascifti = cleandtseries;
    betaMotion=(pinv(Motiontc) * OrigTCS')';
    betaNamesMotion=sprintf('X_Trans\nY_Trans\nZ_Trans\nX_Rot\nY_Rot\nZ_Rot\ndX_Trans\ndY_Trans\ndZ_Trans\ndX_Rot\ndY_Rot\ndZ_Rot\nX_Trans^2\nY_Trans^2\nZ_Trans^2\nX_Rot^2\nY_Rot^2\nZ_Rot^2\ndX_Trans^2\ndY_Trans^2\ndZ_Trans^2\ndX_Rot^2\ndY_Rot^2\ndZ_Rot^2');

        betaNamesPhysio='EV1';
        for i=2:NumPhysioEVs
            betaNamesPhysio=sprintf('%s\n%s',betaNamesPhysio,['EV' num2str(i)]);
        end
        betaNames=sprintf('%s\n%s\n%s\n%s',betaNamesMotion,betaNamesPhysio,betaNamesMotion,betaNamesPhysio);
        if length(PhysiotcOrig)>1
            betaPhysio=(pinv(PhysiotcOrig) * OrigTCS')';
            betaAll=(pinv([Motiontc PhysiotcOrig]) * OrigTCS')';
        else
            betaPhysio=single(zeros(length(betascifti.cdata),NumPhysioEVs));
            betaAll=single(zeros(length(betascifti.cdata),NumPhysioEVs+size(Motiontc,2)));
        end
        betascifti.cdata=[betaMotion betaPhysio betaAll];
    fid = fopen([OutputBetas '_NameFile.txt'],'w');
    fprintf(fid,'%s',betaNames);
    fclose(fid);
    ciftisavereset(betascifti,[OutputBetas '.dtseries.nii'],wbcommand);
    unix([wbcommand ' -cifti-convert-to-scalar ' OutputBetas '.dtseries.nii ROW ' OutputBetas '.dscalar.nii -name-file ' OutputBetas '_NameFile.txt']);
    unix(['rm ' OutputBetas '_NameFile.txt ' OutputBetas '.dtseries.nii']);
end

end

%% MGTR is a function that takes time courses as input and returns
% MGT: mean grayordinate time series
% MGTRtcs: residual time series after regressing out MGT
% MGTbeta: spatial map of the beta of the regression of MGT onto the
%          input time courses
% MGTVar: spatial map of the variance attributable to MGT
% MGTrsq: spatial map of the R^2 (fit) of the MGT regression to the input tcs
%
% Note that the input 'tcs' is not demeaned, nor does the regression 
% include an intercept. However, because the MGT regressor is demeaned 
% prior to the regression, the ensuing MGTbeta isn't impacted by any 
% mean that is present in the input tcs.

function [MGTRtcs,MGT,MGTbeta,MGTVar,MGTrsq] = MGTR(tcs)
    MGT = demean(mean(tcs,1))';
    MGTbeta = pinv(MGT) * tcs';
    MGTRtcs = tcs - (MGT * MGTbeta)';
    MGTVar = var((tcs - MGTRtcs),[],2);
    MGTbeta = MGTbeta';
    
    % compute the R^2 of the MGT to grayordinates
    % Use 'var' as convenient mechanism to ensure that the mean is 
    % removed prior to computation
    SSresid = var(MGTRtcs,[],2);
    SStotal = var(tcs,[],2);
    MGTrsq = 1 - (SSresid./SStotal);
    % Set any instances of Inf or Nan in rsq to zero
    ind = (~isfinite(MGTrsq));
    MGTrsq(ind) = 0;
end
