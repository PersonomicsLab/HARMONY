WORKINGDATAPATH="/media/1TB/Connectome_Project/ac_9_16_09"
Subject="Minn_ac1.nii.gz"
FieldMapFolder="FieldMap_fMRI1"
#FieldMapFolder="FieldMap_fMRI2"
fcMRIFolder="fcMRI1.5mm"
#fcMRIFolder="fcMRI1.5mm"

#Do intitial fcMRI preprocessing including: motion correction, eddy current correction, and distortion correction
#Inputs FieldMap/FieldMapOrig.nii.gz FieldMap/Magnitude1.nii.gz FieldMap/Magnitude2.nii.gz fcMRI/fcMRI"$i".nii.gz
#Output: data.nii.gz, the raw corrected fcMRI data.
function Preprocess_fcMRI {
echo "Preprocessing fcMRI"
DwellTime="0.000490" #0.000590 is reported echo spacing for 3T #0.000420 for 2mm 7T #0.00049 for 1.5mm 7T #PARALELL FACTOR NOT INCORPERATED DO NOT USE IPAT=2 FOR BOTH
TE="0.00102" #0.00246 for 3T, 0.00102 for 7T
FieldMapSmoothing="2" #Use the dimensions of one fieldmap voxel, e.g. 4 for a 4mm isotropic field map voxel
NumRuns="1"
UnwarpDir="y-" #y- for Wash U

#fslmaths "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude1.nii.gz -add "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude2.nii.gz -div 2 "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude.nii.gz #Create average magnitude image from two echo times, Comment Out for 7T
bet "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude.nii.gz "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain.nii.gz -f .35 -m #Brain extract the magnitude image
fslmaths "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMapOrig.nii.gz -div 4096 -mul 3.14159265 -sub 3.14159265 -mas "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_Wrapped.nii.gz -odt float #Rescale Phase Image
prelude -a "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude.nii.gz -p "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_Wrapped.nii.gz -m "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain.nii.gz -o "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_UnWrapped.nii.gz #Unwrap phase image
fslmaths "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_UnWrapped.nii.gz -div $TE -mas "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap #Create field map from phase image
FieldMapMean=`fslstats "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap -M` #Determine if there is a non-zero field map mean (i.e. a bulk translation)
fslmaths "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap -sub $FieldMapMean -mas "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap #Remove non-zero field map mean to avoid bulk translation
#fugue --loadfmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap --smooth3=4 --savefmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_s4 #Regularize field map
fugue --loadfmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap --smooth3=$FieldMapSmoothing --despike --despikethreshold=2.1 --savefmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_s4 #Regularize field map
fugue -v -i "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_s4.nii.gz -w "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain_warpped #Warp the magnitude image according to the expected EPI distortion
if [ $NumRuns -gt 1 ] ; then
MergeSTRING=""
i=1
while [ $i -le $NumRuns ] ; do
  MergeSTRING=`echo "$MergeSTRING"" ""$WORKINGDATAPATH""/"$fcMRIFolder"/fcMRI""$i"".nii.gz"`
  i=`echo "$i + 1" | bc`
done
fslmerge -t "$WORKINGDATAPATH"/"$fcMRIFolder"/fcMRI.nii.gz $MergeSTRING
fi

fslroi "$WORKINGDATAPATH"/"$fcMRIFolder"/fcMRI.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1 0 1 #Extract the first volume
if [ ! -e "$WORKINGDATAPATH"/"$fcMRIFolder"/data_corr.nii.gz ] ; then
  mcflirt -in "$WORKINGDATAPATH"/"$fcMRIFolder"/fcMRI.nii.gz -out "$WORKINGDATAPATH"/"$fcMRIFolder"/data_corr.nii.gz -stages 4 -report #Correct timeseries for motion 
fi
bet "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_brain -m -f .25 #Brain extract the first volume
flirt -dof 6 -in "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain_warpped.nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_brain.nii.gz -out "$WORKINGDATAPATH"/"$FieldMapFolder"/Magnitude_brain_warpped_2_vol1_brain -omat "$WORKINGDATAPATH"/"$FieldMapFolder"/fieldmap2fMRI.mat #Register the warped magnitude image to the first volume and output an affine transformation matrix
flirt -in "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_s4.nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_brain -applyxfm -init "$WORKINGDATAPATH"/"$FieldMapFolder"/fieldmap2fMRI.mat -out "$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_s4_2_vol1_brain #Apply affine transformation matrix to field map
fugue -v -i "$WORKINGDATAPATH"/"$fcMRIFolder"/data_corr.nii.gz --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/"$FieldMapFolder"/FieldMap_s4_2_vol1_brain.nii.gz -u "$WORKINGDATAPATH"/"$fcMRIFolder"/data.nii.gz #Undistort fMRI data with field map
echo "fcMRI Preprocessing Done"
}
Preprocess_fcMRI
fslroi "$WORKINGDATAPATH"/"$fcMRIFolder"/data.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted.nii.gz 0 1
bet "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted.nii.gz "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain -m -f .25
flirt -dof 12 -in "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject"_brain -out "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain2"$Subject"_brain.nii.gz
#fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject" -mas "$WORKINGDATAPATH"/ForFreeSurfer/wmparc_mask.nii.gz "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject"_brain
#flirt -dof 12 -in "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject"_brain -out "$WORKINGDATAPATH"/"$fcMRIFolder"/vol1_undistorted_brain2"$Subject"_brain.nii.gz

