function [ output_args ] = labelmerge(labellist,labelheader,labelname,structure,wbcommand)
%UNTITLED4 Summary of this function goes here
%   Detailed explanation goes here

gii = gifti(labelheader);

fid = fopen(labellist);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
%Array = uint32(zeros(size(gii.cdata)));
for i=1:length(txtfileArray)
    label = txtfileArray{i,1};
    label = gifti(label);
    %Array(:,i) = label.cdata;
    gii.private.data{1,i}.data = label.cdata;
end
%gii.cdata = Array;

save(gii,labelname,'GZipBase64Binary');
unix([wbcommand ' -set-structure ' labelname ' ' structure]);

end

