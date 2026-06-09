function [ output_args ] = ICAHackII(Template,Input,Output,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

cifti = ciftiopen(Template,wbcommand);

nii = niigzopen(Input);

nii = reshape(nii.img,size(nii.img,1)*size(nii.img,2)*size(nii.img,3),size(nii.img,4));

cifti.cdata = nii(1:size(cifti.cdata,1),:);

ciftisave(cifti,Output,wbcommand);
unix([wbcommand ' -cifti-change-timestep ' Output ' -row-timestep 1 ']);

end

