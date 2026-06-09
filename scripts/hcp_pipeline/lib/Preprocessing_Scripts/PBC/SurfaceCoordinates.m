function [ output_args ] = MidthicknessCoordinates(midthickness,header,Output)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

header = gifti(header);

output = header;

midthickness = gifti(midthickness);

output.private.data{1,1}.data = single(midthickness.vertices(:,1));
output.private.data{1,2}.data = single(midthickness.vertices(:,2));
output.private.data{1,3}.data = single(midthickness.vertices(:,3));

save(output,Output);

end

