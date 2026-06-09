function [ output_args ] = RescaleMap(OutputCostFunction,OutputCostFunctionRS,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
cifti = ciftiopen(OutputCostFunction,wbcommand);

cifti.cdata = (cifti.cdata + abs(min(min(cifti.cdata)))) ./ max(max(cifti.cdata + abs(min(min(cifti.cdata)))));

ciftisave(cifti,OutputCostFunctionRS,wbcommand);

end

