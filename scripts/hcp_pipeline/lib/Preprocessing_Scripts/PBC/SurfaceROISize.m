function [ROISize] = SurfaceROISize(path,metric)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
gii = gifti([path '/' metric '.metric']);
gii = gii.cdata;
ROISize = length(find(gii == 2));
unix(['echo ' num2str(ROISize) ' > ' path '/' metric '_tmp.txt']);
end

