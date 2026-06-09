function [ output_args ] = SumOfThreeDSurfaceDistance(initalsphere,finalsphere,output)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

initalsphere = gifti(initalsphere);
finalsphere = gifti(finalsphere);

Displacement = (finalsphere.vertices - initalsphere.vertices);
Distance = sqrt(Displacement(:,1).^2+Displacement(:,2).^2+Displacement(:,3).^2);

SumDistance = sum(Distance);

unix(['echo ' num2str(SumDistance) ' > ' output]);

end

