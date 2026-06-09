function [ output_args ] = generateclassweightings(ROIs,MapsName,OutputWeightingsName,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

ROIs = ciftiopen(ROIs,wbcommand);
Maps = ciftiopen(MapsName,wbcommand);

Classes=zeros(size(Maps.cdata,2),1);
for i=1:size(Maps.cdata,2)
[junk STRING] = unix([wbcommand ' -nifti-information ' MapsName ' -print-xml | grep MapName | cut -d ":" -f 2 | cut -d " " -f 2 | cut -d "<" -f 1 | head -' num2str(i) ' | tail -1']);
if ~(strcmp(STRING(1:5),'Noise'))
    Classes(i) = 1;
end
end

Classes = Classes == 1;

ROIs = ROIs.cdata == 1;

OutputWeightings = Maps.cdata(ROIs,Classes);


save(OutputWeightingsName,'OutputWeightings');

end

