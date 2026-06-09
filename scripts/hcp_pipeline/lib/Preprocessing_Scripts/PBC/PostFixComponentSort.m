function [ output_args ] = PostFixComponentSort(melviewin,melviewout,handclassin,reorder)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here'

[junk val]=unix(['cat ' melviewin ' | wc -l']);

unix(['cat ' melviewin ' | head -' num2str(str2num(val)-1) ' | tail -' num2str(str2num(val)-2) ' | sed "s/, /,/g" | sed "s/Signal,False/1/g" | sed "s/Unclassified Noise,True/0/g" > ' melviewout]);

classification=load(melviewout);

handclass=load(handclassin);

ALL=[1:1:length(classification)]';

handclass=ismember(ALL,handclass');

[junk I]=sort(classification(:,3),'descend');

classification=classification(I,:);

handclass=handclass(I,:);

dlmwrite(reorder,I',' ');

dlmwrite(melviewout,[classification(:,1) handclass classification(:,3)],',');

end
