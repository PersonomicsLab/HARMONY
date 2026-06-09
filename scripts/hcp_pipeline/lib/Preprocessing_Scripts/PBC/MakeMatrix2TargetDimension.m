function [ output_args ] = MakeMatrix2TargetDimension(mask,textout)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
mask=read_avw(mask);
[x,y,z]=ind2sub(size(mask),find(mask));
x=x-1;
y=y-1;
z=z-1;

dlmwrite(textout,[x y z], 'delimiter', ' ');

end

