function [ output_args ] = preprocestcs(dtseries,ICAs,iICAs,wbcommand,Preprocdtseries,confound)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here


dtseries = ciftiopen(dtseries,wbcommand);
ICAs = load(ICAs);
iICAs = load(iICAs);
ICAregdtseries = dtseries;
%ICAregdtseries.cdata = detrend((dtseries.cdata - ([ICAs(:,iICAs) mean(dtseries.cdata)'] * (pinv([ICAs(:,iICAs) mean(dtseries.cdata)'])*dtseries.cdata'))')')';
ICAregdtseries.cdata = detrend(dtseries.cdata')' - ([ones(size(dtseries.cdata,2),1) ICAs(:,iICAs) detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))] * (pinv([ones(size(dtseries.cdata,2),1) ICAs(:,iICAs) detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))])*detrend(dtseries.cdata')))';
cd ..
ciftisave(ICAregdtseries,Preprocdtseries,wbcommand);

dlmwrite(confound,ICAs(:,iICAs), 'delimiter', '\t'); 

end

