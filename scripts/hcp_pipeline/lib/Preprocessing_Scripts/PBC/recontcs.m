function [ output_args ] = recontcs(spatialmaps,ICAs,TR,wbcommand,recondtseriesname,recondspectaname)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
f=1/TR;
win=50;

spatialmaps = ciftiopen(spatialmaps,wbcommand);
ICAs = load(ICAs);
recondtseries = spatialmaps;
recondtseries.cdata = detrend((spatialmaps.cdata * ICAs')')';
ciftisave(recondtseries,recondtseriesname,wbcommand);

P = recondtseries;
P.cdata = [];

for i = 1:size(recondtseries.cdata,1)
  [P.cdata(i,:)]=pwelch(recondtseries.cdata(i,:),win,win/2,2^(nextpow2(win)+1),f);
end
Step = (f/2) / ((2^(nextpow2(win)+1)/2)+1);

ciftisave(P,recondspectaname,wbcommand);

unix([wbcommand ' -cifti-change-timestep ' recondspectaname ' -row-timestep ' num2str(Step)]);
    
end

