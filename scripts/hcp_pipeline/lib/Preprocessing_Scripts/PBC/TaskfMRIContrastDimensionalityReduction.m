function [ output_args ] = TaskfMRIContrastDimensionalityReduction(ContrastsIN,MixingMatrix,ContrastsOut,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
BO=ciftiopen(ContrastsIN,wbcommand);
MixingMatrix=load(MixingMatrix);

NODEts=demean(MixingMatrix); 
betaICA = ((pinv(NODEts) * demean(BO.cdata')))';

BO.cdata=betaICA;
ciftisavereset(BO,ContrastsOut,wbcommand);

end

