WORKINGDATAPATH="/media/1TB/Connectome_Project/ac_9_16_09"
Subject="Minn_ac1"
FieldMapFolder="FieldMap_fMRI1"
#FieldMapFolder="FieldMap_fMRI2"
fcMRIFolder="fcMRI2mm"
#fcMRIFolder="fcMRI1.5mm"

#Do intitial fcMRI preprocessing including: motion correction, eddy current correction, and distortion correction
#Inputs FieldMap/FieldMapOrig.nii.gz FieldMap/Magnitude1.nii.gz FieldMap/Magnitude2.nii.gz fcMRI/fcMRI"$i".nii.gz
#Output: data.nii.gz, the raw corrected fcMRI data.
function Preprocess_fcMRI {
echo "Preprocessing fcMRI"
DwellTime="0.000410" #0.000590 is reported echo spacing #0.000410 for 2mm 7T #0.0005 for 1.5mm 7T
NumRuns="4"
UnwarpDir="y-" #y- for Wash U

#fslmaths "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude1.nii.gz -add "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude2.nii.gz -div 2 "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude.nii.gz #Create average magnitude image from two echo times
bet "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude.nii.gz "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain.nii.gz -f .3 -m #Brain extract the magnitude image
fslmaths "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMapOrig.nii.gz -div 6.28 "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap.nii.gz #Rescale the field map from Hz to Rads/s
#MergeSTRING=""
#i=1
#while [ $i -le $NumRuns ] ; do
  #MergeSTRING=`echo "$MergeSTRING"" ""$WORKINGDATAPATH""/"$fcMRIFolder"/fcMRI""$i"".nii.gz"`
  #i=`echo "$i + 1" | bc`
#done
#fslmerge -t "$WORKINGDATAPATH"/"$fcMRIFolder"/fcMRI.nii.gz $MergeSTRING
fslroi "$WORKINGDATAPATH"/"$fcMRIFolder"/fcMRI.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1 0 1 #Extract the first volume
if [ ! -e "$WORKINGDATAPATH"/"$fcMRIFolder"/data_corr.nii.gz ] ; then
  mcflirt -in "$WORKINGDATAPATH"/"$fcMRIFolder"/fcMRI.nii.gz -out "$WORKINGDATAPATH"/"$fcMRIFolder"/data_corr.nii.gz -stages 4 -report #Correct timeseries for motion 
fi
bet "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_brain -m -f .25 #Brain extract the first volume
fugue -v -i "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap.nii.gz -w "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain_warpped #Warp the magnitude image according to the expected EPI distortion
flirt -dof 6 -in "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain_warpped.nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_brain.nii.gz -out "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain_warpped_2_vol1_brain -omat "$WORKINGDATAPATH"/"$FieldMapFolder"/fieldmap2fMRI.mat #Register the warped magnitude image to the first volume and output an affine transformation matrix
flirt -in "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap.nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_brain -applyxfm -init "$WORKINGDATAPATH"/"$FieldMapFolder"/fieldmap2fMRI.mat -out "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_2_vol1_brain #Apply affine transformation matrix to field map
fugue -v -i "$WORKINGDATAPATH"/"$fcMRIFolder"/data_corr.nii.gz --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_2_vol1_brain.nii.gz -u "$WORKINGDATAPATH"/"$fcMRIFolder"/data.nii.gz #Undistort fMRI data with field map
echo "fcMRI Preprocessing Done"
}
Preprocess_fcMRI
fslroi "$WORKINGDATAPATH"/"$fcMRIFolder"/data.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted.nii.gz 0 1
bet "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain -m -f .25
#flirt -dof 6 -in "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain.nii.gz -ref "$WORKINGDATAPATH"/T1/CutFOVT1.nii.gz -out "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain2CutFOVT1.nii.gz
fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject" -mas "$WORKINGDATAPATH"/ForFreeSurfer/wmparc_mask.nii.gz "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject"_brain
flirt -dof 12 -in "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject"_brain -out "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain2"$Subject"_brain.nii.gz

