function [ output_args ] = detrendfakenifti(nifti)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
nii = niigzopen(nifti);

mat = nii.img;
meanmat = mean(mat,2);
mat = detrend(mat')'+meanmat(:, ones(size(mat,2),1));

mat = reshape(mat,size(nii.img,1),1,1,size(nii.img,2));
nii = make_nii(mat);
niigzsave(nii,nifti)

end

