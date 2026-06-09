function [ output_args ] = DesignLowPassFilter(DesignName,lp,TR)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

Design=load(DesignName);


save_avw(reshape(Design',size(Design,2),1,1,size(Design,1)),DesignName,'f',[1 1 1 TR]);
unix(['fslmaths ' DesignName ' -bptf -1 ' num2str(lp) ' ' DesignName]);
Design=reshape(read_avw(DesignName),size(Design,2),size(Design,1))';

dlmwrite(DesignName,Design,'\t');
end

