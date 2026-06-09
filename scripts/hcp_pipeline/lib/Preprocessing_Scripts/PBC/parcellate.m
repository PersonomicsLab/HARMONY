function [pcii] = parcellate(cii,dlabel)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

for i=1:max(dlabel)
    pcii(i,:)=mean(cii(dlabel==i,:));
end

end

