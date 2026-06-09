function [ output_args ] = NIFTI4DtoGIFTITCS(nifti_file_name,gifti_file_name)
%Convert GIFTI TCS to NIFTI 4D

nii = niigzopen(nifti_file_name);

nii = nii.img;

matrix = squeeze(nii);

gii = gifti(matrix');

save(gii,gifti_file_name,'ExternalFileBinary')

end

