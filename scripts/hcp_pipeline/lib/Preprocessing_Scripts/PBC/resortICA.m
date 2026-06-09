function [ output_args ] = resortICA(inputICAname,templateICAname,outputICAname,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

inputICA=ciftiopen(inputICAname,wbcommand);
templateICA=ciftiopen(templateICAname,wbcommand);

r = corrcoef([templateICA.cdata inputICA.cdata]);
r(r==1) = 0;
[~,I] = max(abs(r));

outputICA = templateICA;

outputICA.cdata = inputICA.cdata(:,I(1:size(templateICA.cdata,2))-size(templateICA.cdata,2));

ciftisave(outputICA,outputICAname,wbcommand);

end

