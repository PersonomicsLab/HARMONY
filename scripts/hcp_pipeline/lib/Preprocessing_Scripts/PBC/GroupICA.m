function [ output_args ] = GroupICA(ICAFolder,ComponentList,Threshold,wbcommand)

sZmaps = ciftiopen([ICAFolder '/melodic_IC_tmp.dtseries.nii'],wbcommand);

class = (sum(abs(sZmaps.cdata) >= Threshold));
class = class > 0;

Signalmat = [];
Noisemat = [];

for j=1:length(class)
   if class(j) == 0
       Noisemat = [Noisemat j];
       unix(['echo ' num2str(j) ': Noise >> ' ComponentList]);
   else
       Signalmat = [Signalmat j];
       unix(['echo ' num2str(j) ': Signal >> ' ComponentList]);
   end
end

dlmwrite([ICAFolder '/Noise.txt'],Noisemat, 'delimiter', ' '); 
dlmwrite([ICAFolder '/Signal.txt'],Signalmat, 'delimiter', ' '); 
end


