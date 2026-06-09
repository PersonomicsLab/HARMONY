function [nii] = niigzopenforceneuro(NIFTI_file_name)
  [var orient] = unix(['LD_LIBRARY_PATH=/usr/lib/fsl/4.1; fslorient ' NIFTI_file_name ]);
  orient = char(orient(1:12));
  switch orient
      case 'NEUROLOGICAL'
          unix(['LD_LIBRARY_PATH=/usr/lib/fsl/4.1; fslchfiletype NIFTI ' NIFTI_file_name '.nii.gz ' NIFTI_file_name 'temp.nii']);
      case 'RADIOLOGICAL'
          unix(['caret_command -file-convert -vc ' NIFTI_file_name 'temp.nii.gz ' NIFTI_file_name 'temp.nii']);
          unix(['nifti_tool  -rm_ext ALL -overwrite -infiles ' NIFTI_file_name 'temp.nii ']);
          disp('Converting From RADIOLOGICAL To NEUROLOGICAL')
  end
  nii = load_nii([NIFTI_file_name 'temp.nii']);
  delete([NIFTI_file_name 'temp.nii']);
end
