function [ meancifti ] = averagedtseries(InputSTRING,output,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

InputSTRING = regexp(InputSTRING, '\ ', 'split');

for i=1:(length(InputSTRING)-1)
    Input = InputSTRING{i};
    cifti = ciftiopen(Input,wbcommand);

    for j=1:size(cifti.cdata,2)
        MergedCellArray{i,j} = cifti.cdata(:,j);
    end
end

for j=1:size(MergedCellArray,2)
    for i=1:size(MergedCellArray,1)
        Array(:,i) = MergedCellArray{i,j};
    end
    Mean(:,j) = mean(Array,2);
end

meancifti = cifti;
meancifti.cdata = Mean;

ciftisave(meancifti,output,wbcommand);
end

