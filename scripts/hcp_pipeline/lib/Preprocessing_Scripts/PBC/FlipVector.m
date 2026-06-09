function [ output_args ] = FlipVector(vectorfolder,VecCompToFlip)
%
VecCompToFlip=4+VecCompToFlip;
Files=textscan(ls(vectorfolder), '%s');
Files=Files{1};
for i=1:length(Files)
    i
    g = gifti([vectorfolder '/' Files{i}]);
    g.private.data{1,VecCompToFlip}.data = g.normals(:,VecCompToFlip) * -1;
    save(g,[vectorfolder '/' Files{i}],'GZipBase64Binary');
end

