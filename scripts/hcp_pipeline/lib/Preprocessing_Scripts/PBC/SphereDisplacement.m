function [ output_args ] = SphereDisplacement(initalsphere,finalsphere,outputname)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

initalsphere = gifti(initalsphere);
finalsphere = gifti(finalsphere);
output = gifti(outputname);

%Displacement
Displacement = single(finalsphere.vertices - initalsphere.vertices);

output.private.data{1,1}.data = Displacement(:,1);
output.private.data{1,2}.data = Displacement(:,2);
output.private.data{1,3}.data = Displacement(:,3);

save(output,outputname,'GZipBase64Binary');

end

