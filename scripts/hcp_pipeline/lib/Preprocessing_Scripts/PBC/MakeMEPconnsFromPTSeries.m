function [ output_args ] = MakeMEPconnsFromPTSeries(PTSeries,Output,PconnHeader,NumRuns,NumTimePoints,NumSubjects,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

cii = ciftiopen(PTSeries,wbcommand);
ciiheader = ciftiopen(PconnHeader,wbcommand);

for i=1:(NumRuns * NumSubjects)
    r = corrcoef(cii.cdata(:,((i-1)*NumTimePoints)+1:i*NumTimePoints)');
    grot(i,:) = r(:);
end

[Znet1,Tnet1]=nets_consistency(grot,0,NumRuns);
ciiheader.cdata=Znet1;
ciftisave(ciiheader,Output,'wb_command');

end

