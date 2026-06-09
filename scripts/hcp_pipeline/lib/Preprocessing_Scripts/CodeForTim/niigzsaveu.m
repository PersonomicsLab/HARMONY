function [] = niigzsave(nii, NIFTI_file_name)
  save_untouch_nii(nii, [NIFTI_file_name '.nii']); 
  gzip([NIFTI_file_name '.nii']);
  delete([NIFTI_file_name '.nii']);
end
