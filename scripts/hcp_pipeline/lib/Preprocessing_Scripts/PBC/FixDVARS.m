function [ output_args ] = FixDVARS(Input,wbcommand,fMRINames,Output)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

DVARS=load(Input);
fid = fopen(fMRINames);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};

fixedDVARS=zeros(length(DVARS),1);

c=1;
for i=1:length(txtfileArray)
    [junk Length] = unix([wbcommand ' -file-information ' txtfileArray{i,1} ' -no-map-info -only-number-of-maps']);
    Length=str2num(Length);
    fixedDVARS(c:c+Length-1,1)=DVARS(c:c+Length-1,1)-median(DVARS(c:c+Length-1,1));
    c=c+Length;
end
    
dlmwrite(Output,fixedDVARS);

end

