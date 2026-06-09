WORKINGDATAPATH="/media/2TBB/Connectome_Project/ks_11_9_09"
FreeSurferName="Minn_ks1.nii.gz"
DTIDataFolder="DTI_ipat3"

#Do intitial DTI preprocessing including: motion correction, eddy current correction, and distortion correction
#Inputs FieldMap/FieldMapOrig.nii.gz FieldMap/Magnitude1.nii.gz FieldMap/Magnitude2.nii.gz DTI/data1"$Phase".nii.gz
#Output: data"$Phase".nii.gz, the raw corrected DTI data.
function Preprocess_DTI {
echo "Preprocessing DTI"
DwellTime="0.000650" #0.000720 is reported echo spacing 3T #0.000410 for 7T 2mm, 0.000490 for 7T 1.5mm ipat=2, 0.000650 for 7T 1.5mm ipat=3
ParallelFactor="3"
DwellTime=`echo "scale=6; $DwellTime / $ParallelFactor" | bc`

#fslmaths "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude1.nii.gz -add "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude2.nii.gz -div 2 "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude.nii.gz #Create average magnitude image from two echo times
bet "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude.nii.gz "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain.nii.gz -f .3 -m #Brain extract the magnitude image
fslmaths "$WORKINGDATAPATH"/FieldMap_DTI/FieldMapOrig.nii.gz -div 4096 -mul 3.14159265 -sub 3.14159265 -mas "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_Wrapped.nii.gz -odt float
prelude -a "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude.nii.gz -p "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_Wrapped.nii.gz -m "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain.nii.gz -o "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_UnWrapped.nii.gz
fslmaths "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_UnWrapped.nii.gz -div 0.00102 -mas "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap
FieldMapMean=`fslstats "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap -M`
fslmaths "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap -sub $FieldMapMean -mas "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap
#fugue --loadfmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap --smooth3=4 --savefmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4 #Regularize field map
fugue --loadfmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap --smooth3=2 --despike --despikethreshold=2.1 --savefmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4 #Regularize field map
for Vars in "up y-" ; do #"up y-" "dn y" for correction of opposing phase encoding directions, "up y-" for a single phase encoding direction
  echo $Vars
  set -- $Vars
  Phase=$1
  UnwarpDir=$2
  if [ ! -e "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr.nii.gz ] ; then
    eddy_correct_highb "$WORKINGDATAPATH"/"$DTIDataFolder"/data1"$Phase".nii.gz "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr.nii.gz 4 9 "$WORKINGDATAPATH"/"$DTIDataFolder"/bvals"$Phase" "$WORKINGDATAPATH"/"$DTIDataFolder"/bvecs"$Phase" #Correct timeseries for motion using interleaved b0 images and modeled diffusion tensor data
  fi
  fslroi "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr.nii.gz "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_corr 0 1 #Extract the first b=0 volume
  bet "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_corr.nii.gz "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_corr_brain -m -f .25 #Brain extract the b=0 image
  fugue -v -i "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4.nii.gz -w "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain_warpped"$Phase" #Warp the magnitude image according to the expected EPI distortion
  flirt -dof 6 -in "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain_warpped"$Phase".nii.gz -ref "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_corr_brain.nii.gz -out "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain_warpped"$Phase"_2_nodif"$Phase"_corr_brain -omat "$WORKINGDATAPATH"/FieldMap_DTI/fieldmap2diff"$Phase".mat #Register the warped magnitude image to the b=0 image and output an affine transformation matrix
  flirt -in "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4.nii.gz -ref "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_corr_brain -applyxfm -init "$WORKINGDATAPATH"/FieldMap_DTI/fieldmap2diff"$Phase".mat -out "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4_2_nodif"$Phase"_corr_brain #Apply affine transformation matrix to field map
  fugue -v -i "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr.nii.gz --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4_2_nodif"$Phase"_corr_brain.nii.gz -u "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase".nii.gz #Undistort diffusion data with field map
  fslroi "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase".nii.gz "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase" 0 1
  bet "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase" "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_brain -m -f .3
  dtifit -k "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase".nii.gz -o "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase" -m "$WORKINGDATAPATH"/"$DTIDataFolder"/nodif"$Phase"_brain_mask -r "$WORKINGDATAPATH"/"$DTIDataFolder"/bvecs"$Phase" -b "$WORKINGDATAPATH"/"$DTIDataFolder"/bvals"$Phase"
  bet "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName" "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -f 0.4
  flirt -in "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -out "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_FA2"$FreeSurferName".nii.gz -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff1.5mm2standard.mat
  convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff1.5mm.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff1.5mm2standard.mat
  flirt -in "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr_initial_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -out "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr_initial_FA2"$FreeSurferName".nii.gz
done
echo "DTI Preprocessing Done"
}
Preprocess_DTI


##Need to put xfms into ForFreeSurfer
##cp "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase"_corr.nii.gz "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase".nii.gz
if [ ! -e "$WORKINGDATAPATH"/data1.5mm ] ; then
  mkdir "$WORKINGDATAPATH"/data1.5mm
fi
if [ ! -e "$WORKINGDATAPATH"/data1.5mm/xfms ] ; then
  mkdir "$WORKINGDATAPATH"/data1.5mm/xfms
fi

cp "$WORKINGDATAPATH"/"$DTIDataFolder"/data"$Phase".nii.gz "$WORKINGDATAPATH"/data1.5mm/data.nii.gz
cp "$WORKINGDATAPATH"/"$DTIDataFolder"/bvecsup "$WORKINGDATAPATH"/data1.5mm/bvecs
cp "$WORKINGDATAPATH"/"$DTIDataFolder"/bvalsup "$WORKINGDATAPATH"/data1.5mm/bvals
##cp "$WORKINGDATAPATH"/T1/CutFOVT1.nii.gz "$WORKINGDATAPATH"/data/CutFOVT1.nii.gz
#fslroi "$WORKINGDATAPATH"/data/data.nii.gz "$WORKINGDATAPATH"/data/nodif 0 1
#bet "$WORKINGDATAPATH"/data/nodif "$WORKINGDATAPATH"/data/nodif_brain -m -f .3
#dtifit -k "$WORKINGDATAPATH"/data/data.nii.gz -o "$WORKINGDATAPATH"/data/data -m "$WORKINGDATAPATH"/data/nodif_brain_mask -r "$WORKINGDATAPATH"/data/bvecs -b "$WORKINGDATAPATH"/data/bvals
##bet "$WORKINGDATAPATH"/data/CutFOVT1.nii.gz "$WORKINGDATAPATH"/data/CutFOVT1_brain.nii.gz -f .4
##flirt -dof 6 -interp sinc -sincwindow hanning -sincwidth 7 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/data/CutFOVT1_brain.nii.gz -omat "$WORKINGDATAPATH"/data/xfms/diff2str.mat -out "$WORKINGDATAPATH"/data/data_FA2CutFOVT1_brain.nii.gz
#flirt -dof 6 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brainmask -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2fs.mat
#convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/fs2diff.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2fs.mat
#flirt -dof 6 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/data/T1Struct.nii.gz -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
#convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
flirt -interp nearestneighbour -in "$WORKINGDATAPATH"/ForFreeSurfer/wmparc_mask.nii.gz -ref "$WORKINGDATAPATH"/"$DTIDataFolder"/dataup_FA.nii.gz -applyxfm -init "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff1.5mm.mat -out "$WORKINGDATAPATH"/data1.5mm/nodif_brain_mask
fslmaths "$WORKINGDATAPATH"/data1.5mm/nodif_brain_mask -bin -dilD "$WORKINGDATAPATH"/data1.5mm/nodif_brain_mask
caret_command -volume-fill-holes "$WORKINGDATAPATH"/data1.5mm/nodif_brain_mask.nii.gz "$WORKINGDATAPATH"/data1.5mm/nodif_brain_mask.nii.gz
dtifit -k "$WORKINGDATAPATH"/data1.5mm/data.nii.gz -o "$WORKINGDATAPATH"/data1.5mm/data -m "$WORKINGDATAPATH"/data1.5mm/nodif_brain_mask -r "$WORKINGDATAPATH"/data1.5mm/bvecs -b "$WORKINGDATAPATH"/data1.5mm/bvals
flirt -interp sinc -sincwindow hanning -sincwidth 7 -in "$WORKINGDATAPATH"/data1.5mm/data_FA.nii.gz -ref "$WORKINGDATAPATH"/data/T1Struct.nii.gz -omat "$WORKINGDATAPATH"/data1.5mm/xfms/diff1.5mm2standard.mat -out "$WORKINGDATAPATH"/data1.5mm/data_FA2T1Struct.nii.gz
convert_xfm -omat "$WORKINGDATAPATH"/data1.5mm/xfms/standard2diff1.5mm.mat -inverse "$WORKINGDATAPATH"/data1.5mm/xfms/diff1.5mm2standard.mat
cp "$WORKINGDATAPATH"/data1.5mm/xfms/diff1.5mm2standard.mat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff1.5mm2standard.mat
cp "$WORKINGDATAPATH"/data1.5mm/xfms/standard2diff1.5mm.mat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff1.5mm.mat
fslcpgeom "$WORKINGDATAPATH"/data/data_FA.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
fslswapdim "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz -x y z "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
