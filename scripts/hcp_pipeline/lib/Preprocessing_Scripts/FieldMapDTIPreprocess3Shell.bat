WORKINGDATAPATH="/media/1TB/Connectome_Project/ac_9_23_09"
FreeSurferName="Minn_ac1"

#Do intitial DTI preprocessing including: motion correction, eddy current correction, and distortion correction
#Inputs FieldMap/FieldMapOrig.nii.gz FieldMap/Magnitude1.nii.gz FieldMap/Magnitude2.nii.gz DTI/data1"$Shell""$Phase".nii.gz
#Output: data"$Shell""$Phase".nii.gz, the raw corrected DTI data.
function Preprocess_DTI {
echo "Preprocessing DTI"
DwellTime="0.000410" #0.000720 is reported echo spacing 3T #0.000410 for 7T
ParallelFactor="2"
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
for Vars in "up y- 1k" "up y- 2k" "up y- 3k" ; do #"up y-" "dn y" for correction of opposing phase encoding directions, "up y-" for a single phase encoding direction
  echo $Vars
  set -- $Vars
  Phase=$1
  UnwarpDir=$2
  Shell=$3
  if [ ! -e "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_corr.nii.gz ] ; then
    eddy_correct_highb "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_corr.nii.gz 4 9 "$WORKINGDATAPATH"/DTI/bvals"$Shell""$Phase" "$WORKINGDATAPATH"/DTI/bvecs"$Shell""$Phase" #Correct timeseries for motion using interleaved b0 images and modeled diffusion tensor data
  fi
  fslroi "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_corr.nii.gz "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_corr 0 1 #Extract the first b=0 volume
  bet "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_corr.nii.gz "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_corr_brain -m -f .25 #Brain extract the b=0 image
  fugue -v -i "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4.nii.gz -w "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain_warpped"$Shell""$Phase" #Warp the magnitude image according to the expected EPI distortion
  flirt -dof 6 -in "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain_warpped"$Shell""$Phase".nii.gz -ref "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_corr_brain.nii.gz -out "$WORKINGDATAPATH"/FieldMap_DTI/Magnitude_brain_warpped"$Shell""$Phase"_2_nodif"$Shell""$Phase"_corr_brain -omat "$WORKINGDATAPATH"/FieldMap_DTI/fieldmap2diff"$Shell""$Phase".mat #Register the warped magnitude image to the b=0 image and output an affine transformation matrix
  flirt -in "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4.nii.gz -ref "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_corr_brain -applyxfm -init "$WORKINGDATAPATH"/FieldMap_DTI/fieldmap2diff"$Shell""$Phase".mat -out "$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4_2_nodif"$Shell""$Phase"_corr_brain #Apply affine transformation matrix to field map
  fugue -v -i "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_corr.nii.gz --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/FieldMap_DTI/FieldMap_s4_2_nodif"$Shell""$Phase"_corr_brain.nii.gz -u "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz #Undistort diffusion data with field map
  fslroi "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase" 0 1
  #bet "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase" "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_brain -m -f .3
  #dtifit -k "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz -o "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase" -m "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"_brain_mask -r "$WORKINGDATAPATH"/DTI/bvecs"$Shell""$Phase" -b "$WORKINGDATAPATH"/DTI/bvals"$Shell""$Phase"
  #flirt -in "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_FA.nii.gz -ref "$WORKINGDATAPATH"/data/T1StructII.nii.gz -out "$WORKINGDATAPATH"/data/data"$Shell""$Phase"_FA2T1StructII.nii.gz
  #lirt -in "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_corr_initial_FA.nii.gz -ref "$WORKINGDATAPATH"/data/T1StructII.nii.gz -out "$WORKINGDATAPATH"/data/data"$Shell""$Phase"_corr_initial_FA2T1StructII.nii.gz
done
echo "DTI Preprocessing Done"
}
Preprocess_DTI

for Shell in 1k 2k 3k ; do
  if [ ! -e "$WORKINGDATAPATH"/data"$Shell" ] ; then
    mkdir "$WORKINGDATAPATH"/data"$Shell"/
  fi
  flirt -in "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase" -ref "$WORKINGDATAPATH"/DTI/nodif1k"$Phase" -omat "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"2nodif1k"$Phase".mat -out "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"2nodif1k"$Phase".nii.gz
  flirt -in "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz -ref "$WORKINGDATAPATH"/DTI/nodif1k"$Phase" -applyxfm -init "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"2nodif1k"$Phase".mat -out "$WORKINGDATAPATH"/data"$Shell"/data.nii.gz
  Tbvecs.sh "$WORKINGDATAPATH"/DTI/bvecs"$Shell"up "$WORKINGDATAPATH"/data"$Shell"/bvecs -m "$WORKINGDATAPATH"/DTI/nodif"$Shell""$Phase"2nodif1k"$Phase".mat
  cp "$WORKINGDATAPATH"/DTI/bvals"$Shell"up "$WORKINGDATAPATH"/data"$Shell"/bvals
  #cp "$WORKINGDATAPATH"/DTI/bvecs"$Shell"up "$WORKINGDATAPATH"/data"$Shell"/bvecs
  #fslroi "$WORKINGDATAPATH"/data"$Shell"/data.nii.gz "$WORKINGDATAPATH"/data"$Shell"/nodif.nii.gz 0 1
  #bet "$WORKINGDATAPATH"/data"$Shell"/nodif.nii.gz "$WORKINGDATAPATH"/data"$Shell"/nodif_brain.nii.gz -m -f .3
  #dtifit -k "$WORKINGDATAPATH"/data"$Shell"/data.nii.gz -o "$WORKINGDATAPATH"/data"$Shell"/data -m "$WORKINGDATAPATH"/data"$Shell"/nodif_brain_mask.nii.gz -r "$WORKINGDATAPATH"/data"$Shell"/bvecs -b "$WORKINGDATAPATH"/data"$Shell"/bvals
done

fslmerge -t "$WORKINGDATAPATH"/data/data.nii.gz "$WORKINGDATAPATH"/data1k/data.nii.gz "$WORKINGDATAPATH"/data2k/data.nii.gz "$WORKINGDATAPATH"/data3k/data.nii.gz
BVALS=`cat "$WORKINGDATAPATH"/data1k/bvals "$WORKINGDATAPATH"/data2k/bvals "$WORKINGDATAPATH"/data3k/bvals`
echo $BVALS > "$WORKINGDATAPATH"/data/bvals
BVECSx="$(cat "$WORKINGDATAPATH"/data1k/bvecs | head -1 | tail -1) $(cat "$WORKINGDATAPATH"/data2k/bvecs | head -1 | tail -1) $(cat "$WORKINGDATAPATH"/data3k/bvecs | head -1 | tail -1)"
BVECSy="$(cat "$WORKINGDATAPATH"/data1k/bvecs | head -2 | tail -1) $(cat "$WORKINGDATAPATH"/data2k/bvecs | head -2 | tail -1) $(cat "$WORKINGDATAPATH"/data3k/bvecs | head -2 | tail -1)"
BVECSz="$(cat "$WORKINGDATAPATH"/data1k/bvecs | head -3 | tail -1) $(cat "$WORKINGDATAPATH"/data2k/bvecs | head -3 | tail -1) $(cat "$WORKINGDATAPATH"/data3k/bvecs | head -3 | tail -1)"

if [ -e "$WORKINGDATAPATH"/data/bvecs ] ; then
  rm "$WORKINGDATAPATH"/data/bvecs
fi

echo $BVECSx >> "$WORKINGDATAPATH"/data/bvecs
echo $BVECSy >> "$WORKINGDATAPATH"/data/bvecs
echo $BVECSz >> "$WORKINGDATAPATH"/data/bvecs

fslroi "$WORKINGDATAPATH"/data/data.nii.gz "$WORKINGDATAPATH"/data/nodif.nii.gz 0 1
bet "$WORKINGDATAPATH"/data/nodif.nii.gz "$WORKINGDATAPATH"/data/nodif_brain.nii.gz -m -f .3
dtifit -k "$WORKINGDATAPATH"/data/data.nii.gz -o "$WORKINGDATAPATH"/data/data -m "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz -r "$WORKINGDATAPATH"/data/bvecs -b "$WORKINGDATAPATH"/data/bvals

bet "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName" "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -f .4
flirt -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -out "$WORKINGDATAPATH"/data/data_FA2"$FreeSurferName"_brain.nii.gz -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
cp -r "$WORKINGDATAPATH"/ForFreeSurfer/xfms "$WORKINGDATAPATH"/data/xfms
flirt -interp nearestneighbour -in "$WORKINGDATAPATH"/ForFreeSurfer/wmparc_mask.nii.gz -ref "$WORKINGDATAPATH"/data/data_FA.nii.gz -applyxfm -init "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -out "$WORKINGDATAPATH"/data/nodif_brain_mask
fslmaths "$WORKINGDATAPATH"/data/nodif_brain_mask -bin -dilD "$WORKINGDATAPATH"/data/nodif_brain_mask
caret_command -volume-fill-holes "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
#fslcpgeom "$WORKINGDATAPATH"/data/data_FA.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
#fslswapdim "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz -x y z "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz

for Shell in 1k 2k 3k ; do
  cp "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz "$WORKINGDATAPATH"/data"$Shell"/nodif_brain_mask.nii.gz
  dtifit -k "$WORKINGDATAPATH"/data"$Shell"/data.nii.gz -o "$WORKINGDATAPATH"/data"$Shell"/data -m "$WORKINGDATAPATH"/data"$Shell"/nodif_brain_mask.nii.gz -r "$WORKINGDATAPATH"/data"$Shell"/bvecs -b "$WORKINGDATAPATH"/data"$Shell"/bvals
done

dtifit -k "$WORKINGDATAPATH"/data/data.nii.gz -o "$WORKINGDATAPATH"/data/data -m "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz -r "$WORKINGDATAPATH"/data/bvecs -b "$WORKINGDATAPATH"/data/bvals
flirt -interp sinc -sincwindow hanning -sincwidth 7 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat -out "$WORKINGDATAPATH"/data/data_FA2T1Struct.nii.gz
convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
cp -r "$WORKINGDATAPATH"/ForFreeSurfer/xfms "$WORKINGDATAPATH"/data/xfms


##Need to put xfms into ForFreeSurfer
##cp "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase"_corr.nii.gz "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz
#cp "$WORKINGDATAPATH"/DTI/data"$Shell""$Phase".nii.gz "$WORKINGDATAPATH"/data/data.nii.gz
#cp "$WORKINGDATAPATH"/DTI/bvecs "$WORKINGDATAPATH"/data/bvecs
#cp "$WORKINGDATAPATH"/DTI/bvals "$WORKINGDATAPATH"/data/bvals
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
#flirt -interp nearestneighbour -in "$WORKINGDATAPATH"/ForFreeSurfer/wmparc_mask.nii.gz -ref "$WORKINGDATAPATH"/data/data_FA.nii.gz -applyxfm -init "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -out "$WORKINGDATAPATH"/data/nodif_brain_mask
#fslmaths "$WORKINGDATAPATH"/data/nodif_brain_mask -bin -dilD "$WORKINGDATAPATH"/data/nodif_brain_mask
#caret_command -volume-fill-holes "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
#dtifit -k "$WORKINGDATAPATH"/data/data.nii.gz -o "$WORKINGDATAPATH"/data/data -m "$WORKINGDATAPATH"/data/nodif_brain_mask -r "$WORKINGDATAPATH"/data/bvecs -b "$WORKINGDATAPATH"/data/bvals
#flirt -interp sinc -sincwindow hanning -sincwidth 7 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/data/T1Struct.nii.gz -omat "$WORKINGDATAPATH"/data/xfms/diff2standard.mat -out "$WORKINGDATAPATH"/data/data_FA2T1Struct.nii.gz
#convert_xfm -omat "$WORKINGDATAPATH"/data/xfms/standard2diff.mat -inverse "$WORKINGDATAPATH"/data/xfms/diff2standard.mat
#cp "$WORKINGDATAPATH"/data/xfms/diff2standard.mat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
#cp "$WORKINGDATAPATH"/data/xfms/standard2diff.mat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat
#fslcpgeom "$WORKINGDATAPATH"/data/data_FA.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
#fslswapdim "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz -x y z "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
