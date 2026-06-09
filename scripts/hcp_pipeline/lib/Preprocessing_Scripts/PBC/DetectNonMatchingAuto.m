function [ output_args ] = DetectNonMatchingAuto(NoiseICAs,HandNoiseICAs,NonMatchingComponentsName,ReclassifyAsNoiseName,ReclassifyAsSignalName,NumICAs,Subject,rfMRIName)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

NoiseICAs = load(NoiseICAs);
HandNoiseICAs = load(HandNoiseICAs);

NonMatchingComponents = [];
ReclassifyAsSignal = [];
ReclassifyAsNoise = [];

for i=1:NumICAs
    if ismember(i,NoiseICAs) && ~ismember(i,HandNoiseICAs)
        NonMatchingComponents = [NonMatchingComponents i];
        ReclassifyAsSignal = [ReclassifyAsSignal i];
        disp([Subject ' ' rfMRIName ' ICA Component ' num2str(i) ' NonMatching Noise, ReclassifyAsSignal']);
    elseif ~ismember(i,NoiseICAs) && ismember(i,HandNoiseICAs)
        NonMatchingComponents = [NonMatchingComponents i];
        ReclassifyAsNoise = [ReclassifyAsNoise i];
        disp([Subject ' ' rfMRIName ' ICA Component ' num2str(i) ' NonMatching Signal, ReclassifyAsNoise']);
    end
end

dlmwrite(NonMatchingComponentsName,NonMatchingComponents, 'delimiter', ' '); 
dlmwrite(ReclassifyAsNoiseName,ReclassifyAsNoise, 'delimiter', ' '); 
dlmwrite(ReclassifyAsSignalName,ReclassifyAsSignal, 'delimiter', ' '); 

end

