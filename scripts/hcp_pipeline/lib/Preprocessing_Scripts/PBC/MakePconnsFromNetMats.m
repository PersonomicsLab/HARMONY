function [ output_args ] = MakePconnsFromNetMats(OutputName,NetMats,PconnHeader,NumRuns,i,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

load(NetMats);
cii = ciftiopen(PconnHeader,wbcommand);

cii.cdata = reshape(mean(grot((i*NumRuns)-(NumRuns-1):i*NumRuns,:)),size(cii.cdata,1),size(cii.cdata,2));

ciftisave(cii,OutputName,wbcommand);

end

