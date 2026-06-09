function [ mergedcifti ] = extractcontrast(InputSTRING,output,contrastnumber,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

InputSTRING = regexp(InputSTRING, '\ ', 'split');

for i=1:(length(InputSTRING)-1)
    Input = InputSTRING{i};
    cifti = ciftiopen(Input,wbcommand);

    MergedArray(:,i) = cifti.cdata(:,contrastnumber);
end

mergedcifti = cifti;
mergedcifti.cdata = MergedArray;

ciftisave(mergedcifti,output,wbcommand);
end

