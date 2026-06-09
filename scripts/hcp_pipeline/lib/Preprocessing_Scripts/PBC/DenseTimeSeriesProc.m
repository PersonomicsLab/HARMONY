function [ output_args ] = DenseTimeSeriesProc(dir,subject,InputName,results,fcMRIsFolder,dataFolder)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

%loPassfreq = 0.08;
%hiPassfreq = [];
%sampleFreq = 1/3;
%type = 'low';

Volumes = niigzopenforceneuro([dir '/' dataFolder '/' InputName]);
RegressorROI = niigzopenforceneuro([dir '/' fcMRIsFolder '/AllRegressors']);
motion = load([dir '/' fcMRIsFolder '/movement_regressor.dat']);

flats = reshape(Volumes.img, (size(Volumes.img,1) * size(Volumes.img,2) * size(Volumes.img,3)), size(Volumes.img,4));
flatl = reshape((RegressorROI.img == 1),(size(Volumes.img,1) * size(Volumes.img,2) * size(Volumes.img,3)),1);

RegressorVox = flats(flatl,:);
clear flats flatl Volumes RegressorROI

tcs = gifti([dir '/ForFreeSurfer/Results/' results '_tcs.gii']);
tcs = tcs.cdata;

[wholebrain trash] = eigs(double(cov(tcs)),1);
wholebrain = single(wholebrain);
initial = [wholebrain motion];
beta = (tcs * initial) / (initial' * initial);
tcs_initial_reg = tcs - (beta * initial');

beta = (RegressorVox * initial) / (initial' * initial);
RegressorVox_initial_reg = RegressorVox - (beta * initial');

[regs trash] = eigs(double(cov(RegressorVox_initial_reg)),10);
regs = single(regs);

beta_tcs = (tcs_initial_reg * regs) / (regs' * regs);
beta_regvox = (RegressorVox_initial_reg * regs) / (regs' * regs);
beta_tcs_abs_mean = mean(abs(beta_tcs),1);
beta_regvox_abs_mean = mean(abs(beta_regvox),1);
criterion = beta_regvox_abs_mean ./ beta_tcs_abs_mean;
criterionL = criterion > 2;
final_reg = regs(:, criterionL);
final_beta = (tcs_initial_reg * final_reg) / (final_reg' * final_reg);
tcs_final_reg = tcs_initial_reg - (final_beta * final_reg');
%filtered_signal = filtfiltwrapper(tcs_final_reg, loPassfreq, hiPassfreq, sampleFreq, type);
%save(gifti(filtered_signal),'fcMRI1_tcs_final_reg.gii','ExternalFileBinary');
save(gifti(tcs_final_reg),[dir '/ForFreeSurfer/Results/' results '_tcs_final_reg.gii'],'ExternalFileBinary');
unix(['/media/hippocampus/caret6_distribution/caret6/bin_linux64/caret6_command -gifti-to-cifti ' dir '/ForFreeSurfer/Results/' results '_tcs_final_reg.gii ' dir '/ForFreeSurfer/Results/' results '_tcs_final_reg.dtseries.nii NIFTI_INTENT_CONNECTIVITY_DENSE_TIME -cifti-header ' dir '/ForFreeSurfer/Results/' results '_tcs.txt'])

end

%Bandpass sampleFreq = 1/TR type=low loPassfreq = 0.08hz hiPassfreq = [];
function  [filtered_signal] = filtfiltwrapper(data, loPassfreq, hiPassfreq, sampleFreq, type)
if nargin == 5
    [b, a]=butter(3, [(loPassfreq/sampleFreq)*2 (hiPassfreq/sampleFreq)*2],type);
    filtered_signal = filtfilt(b, a, double(data));
elseif nargin == 4
    if strcmp(type,'low')
        [b, a]=butter(3, [(loPassfreq/sampleFreq)*2],type);
        filtered_signal = filtfilt(b, a, double(data));
    elseif strcmp(type,'high')
        [b, a]=butter(3, [(hiPassfreq/sampleFreq)*2],type);
        filtered_signal = filtfilt(b, a, double(data));
    end
end


end

