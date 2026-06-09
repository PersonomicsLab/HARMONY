function [] = mergedtseries(InputSTRING,output,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

%dirSTRING = regexp(dirSTRING, '\ ', 'split');

%cd(dirSTRING{1});
InputSTRING = regexp(InputSTRING, '\ ', 'split');
cifti = ciftiopen(InputSTRING{1},wbcommand);
ciftimerge = cifti.cdata;

for i=2:(length(InputSTRING)-1)
    %cd(dirSTRING{i});
    cifti = ciftiopen(InputSTRING{i},wbcommand);
    ciftimerge = [ciftimerge cifti.cdata];
end

ciftiout = cifti;
ciftiout.cdata = ciftimerge;

ciftisave(ciftiout,output,wbcommand);
end

