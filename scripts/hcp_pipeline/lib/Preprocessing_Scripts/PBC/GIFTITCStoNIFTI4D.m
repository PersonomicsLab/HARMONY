function [ output_args ] = GIFTITCStoNIFTI4D(gifti_file_name,nifti_file_name)
%Convert GIFTI TCS to NIFTI 4D

gii = gifti(gifti_file_name);

giimatrix=single(zeros(length(gii.cdata),length(gii.private.data)));

for i = 1:length(gii.private.data)
    giimatrix(:,i) = gii.private.data{i}.data;
end

matrix = reshape(giimatrix,size(giimatrix,1),1,1,size(giimatrix,2));
nii = make_nii(matrix);
niigzsave(nii,nifti_file_name)

end

