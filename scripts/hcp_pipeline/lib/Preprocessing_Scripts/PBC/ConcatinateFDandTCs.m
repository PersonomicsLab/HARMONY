function [ output_args ] = ConcatinateFDandTCs(dtseriesName,motionparameters,wbcommand,ROIsName,ROItcsName,FDName)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
i=1;
stage=1;
dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
dtseries.cdata = demean(dtseries.cdata')'./10;
unix(['cp ' ROIsName '.dtseries.nii ' dtseriesName '_ROIs.dtseries.nii']);
ROIs = ciftiopen([dtseriesName '_ROIs.dtseries.nii'],wbcommand);
unix(['rm ' dtseriesName '_ROIs.dtseries.nii']);
confounds=load([motionparameters '.txt']);

QC(i).TRskip=0;
QC(i).tc(:,:,stage)=gettcs(ROIs.cdata,dtseries.cdata);

[drmstotal drmstrans drmsrot drmscol ddt_mvm] = rdat_calculations(confounds(:,7:12),QC(i).TRskip,50);
FD=(sum(abs(ddt_mvm),2));
QC(i).FD=FD;

if exist(ROItcsName,'file');
    ROItcs = load(ROItcsName);
    ROItcs = [ROItcs ; QC(i).tc(:,:,stage)];
    dlmwrite(ROItcsName,ROItcs, 'delimiter', '\t'); 
else
    ROItcs = [QC(i).tc(:,:,stage)];
    dlmwrite(ROItcsName,ROItcs, 'delimiter', '\t');     
end

if exist(FDName,'file');
    FD = load(FDName);
    FD = [FD ; QC(i).FD];
    dlmwrite(FDName,FD, 'delimiter', '\t'); 
else
    FD = [QC(i).FD];
    dlmwrite(FDName,FD, 'delimiter', '\t');     
end

end

