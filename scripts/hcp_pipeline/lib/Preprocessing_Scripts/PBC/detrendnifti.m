function [ output_args ] = detrendnifti(nifti)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
nii = niigzopen(nifti);

mat = reshape(nii.img,size(nii.img,1)*size(nii.img,2)*size(nii.img,3),size(nii.img,4));
mat = detrend(mat')';

nii.img = reshape(mat,size(nii.img,1),size(nii.img,2),size(nii.img,3),size(nii.img,4));
niigzsave(nii,nifti);

end

