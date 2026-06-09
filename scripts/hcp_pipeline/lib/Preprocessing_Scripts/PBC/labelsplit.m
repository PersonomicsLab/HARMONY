function [ output_args ] = labelsplit(label,labelheader,labelname,structure,wbcommand)
%UNTITLED3 Summary of this function goes here
%   Detailed explanation goes here

giilabel = gifti(label);
matrix = giilabel.cdata;
giilabel = giilabel.private;
gii = gifti(labelheader);

for i=1:size(matrix,2)
    newgii = gii;
    newgii.cdata = matrix(:,i);
    Name=giilabel.data{1,i}.metadata(1, 2).value;
    Names=strsplit(Name,'_');
    Name=Names{1,1};
    save(newgii,[Name '.' labelname '.label.gii'],'GZipBase64Binary');
    unix([wbcommand ' -set-map-names ' Name '.' labelname '.label.gii -map 1 ' Name]);
    unix([wbcommand ' -set-structure ' Name '.' labelname '.label.gii ' structure]);
end

end

