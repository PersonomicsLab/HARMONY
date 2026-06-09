function [ output_args ] = MIGP(StudyFolder,Subjlist,fMRINames,ProcSTRING,wbcommand,dPCAint,dPCA,outputPCA)

Subjlist=myreadtext(Subjlist);

vnsum=[];
c=1;
for s=1:length(Subjlist)
    s
    grot=[];
    for f=1:length(fMRINames)
        f
        dtseries=[StudyFolder '/' num2str(Subjlist{s}) '/MNINonLinear/Results/' fMRINames{f} '/' fMRINames{f} ProcSTRING '.dtseries.nii']
        vn=[StudyFolder '/' num2str(Subjlist{s}) '/MNINonLinear/Results/' fMRINames{f} '/' fMRINames{f} ProcSTRING '_vn.dscalar.nii']
        if exist(dtseries)
            vn = ciftiopen(vn,wbcommand);
            if isempty(vnsum)
                vnsum=vn.cdata*0;
            end
            dtseries = ciftiopen(dtseries,wbcommand);
            grot=[grot demean(dtseries.cdata,2)./repmat(max(vn.cdata,0.001),1,size(dtseries.cdata,2))];
            vnsum = vnsum + vn.cdata;
            c=c+1;
        end
    end
    if s == 1
        W=double(grot)'; clear grot;
    elseif s > 1
        W=[W; double(grot)']; clear grot;
        [uu,dd]=eigs(W*W',min(dPCAint,size(W,1)-1));  W=uu'*W; clear uu dd; % reduce W to dPCAint eigenvectors
    end         
end
            
BO = dtseries;
BO.cdata=single(W(1:min(dPCA,size(W,1)-1),:)');
ciftisavereset(BO,[outputPCA '_PCA.dtseries.nii'],wbcommand);
VNMean=vn;
VNMean.cdata=vnsum./c;
ciftisavereset(VNMean,[outputPCA '_meanvn.dscalar.nii'],wbcommand);

end

function lines = myreadtext(filename)
    fid = fopen(filename);
    if fid < 0
        error(['unable to open file ' filename]);
    end
    array = textscan(fid, '%s', 'Delimiter', {' '});
    fclose(fid);
    lines = array{1};
end
