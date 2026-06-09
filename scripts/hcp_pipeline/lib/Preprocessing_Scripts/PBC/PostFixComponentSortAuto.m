function [ output_args ] = PostFixComponentSort(classprobin,classprobout,reorder)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here'


classification=load(classprobin);

classification=mean(classification,2);

[junk I]=sort(classification(:,1),'descend');

classification=classification(I,1);

dlmwrite(reorder,I',' ');

dlmwrite(classprobout,classification,',');
end
