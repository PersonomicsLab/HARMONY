function [nii] = niigzopen(NIFTI_file_name)
  gunzip([NIFTI_file_name '.nii.gz']);
  nii = load_nii([NIFTI_file_name '.nii']);
  delete([NIFTI_file_name '.nii']);
end
