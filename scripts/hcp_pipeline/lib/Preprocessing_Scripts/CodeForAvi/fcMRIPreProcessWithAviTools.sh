#!/bin/bash
set -xv
Path="$1"
Subject="$2"
fcMRIImageFolder="$3"
FieldMapImageFolder="$4"
DataFolder="$5"
NameOffcMRI="$6"
CommonFolder="/media/2TBB/Connectome_Project/CommonFiles"
WORKINGDATAPATH="$Path/$Subject"

DwellTime="0.000590" #0.000590 is reported echo spacing for 3T #0.000410 for 2mm 7T #0.0005 for 1.5mm 7T
TE="0.00246" #0.00246 for 3T, 0.00102 for 7T
FieldMapSmoothing="4" #Use the dimensions of one fieldmap voxel, e.g. 4 for a 4mm isotropic field map voxel
NumRuns="4"
UnwarpDir="y-" #y- for Wash U

FinalFcMRIResolution="3" #in mm
DilationOfGreyMatter="" #can be "-dilD" or "" depending on if regressors are to be eroded by voxels surrounding greymatter of interest or not
EdgeSizeOfNonParcellatedROIs="30" #in voxels
MinROISize="30"

imgblur="0" #in mm, zero to disable"
#AviToolsSection: Do BOLD processing through Motion Correction
################################################################################################################################################################
skip=0 #Volumes to Skip From Alex's Script 4
TR_vol=2.500 #In Seconds
TR_slc=0.078125 #In Seconds
epidir=0 #From Alex's Script
normode=0 #From Alex's Script
bandpasslow=0 #From Alex's Script 0.009 in hz, maybe shouldn't use it
bandpasshigh=0.08 #From Alex's Script in hz
blur=0 #From Alex's Script 0.735452, set to 0 to disable

if [ -e "$WORKINGDATAPATH"/"$fcMRIImageFolder"/runs.lst ] ; then
  rm "$WORKINGDATAPATH"/"$fcMRIImageFolder"/runs.lst
fi

if [ ! -e "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection ] ; then
  mkdir "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection
fi

i=1
while [ $i -le $NumRuns ] ; do
  gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"Orig.nii.gz
  nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"Orig.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i".4dfp.ifh
  gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"Orig.nii
  rmspike_4dfp -n$skip -x33 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i".4dfp.ifh
  frame_align_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp.4dfp.ifh $skip -TR_vol $TR_vol -TR_slc $TR_slc -d $epidir #Slice Timing Correction Need to include
  deband_4dfp -n$skip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln.4dfp.ifh
  echo "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd.4dfp.ifh >> "$WORKINGDATAPATH"/"$fcMRIImageFolder"/runs.lst
  i=`echo "$i + 1" | bc`
done

cross_realign3d_4dfp -n$skip -qv$normode -l"$WORKINGDATAPATH"/"$fcMRIImageFolder"/runs.lst

FSLMERGESTRING=""
i=1
while [ $i -le $NumRuns ] ; do
  normalize_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_r3d_avg
  file="$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_r3d_avg_norm.4dfp.img.rec
  f=`head $file | awk '/original/{print 1000/$NF}'` #Looks for the original mode intensity in the rec file and divides 1000 by it to generate a scaling factor
  echo "f=""$f"
  scale_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd $f -anorm
  if [ $imgblur -gt "0" ] ; then
    imgblur_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_norm.4dfp.ifh $imgblur
    imgblurr=`echo "$imgblur * 10" | bc | awk '{print int($1+0.5)}'`
    imgblurr=`echo "_b""$imgblurr"`
  fi
  nifti_4dfp -n "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_norm"$imgblurr".4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i".nii
  gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i".nii
  mat2dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_xr3d.mat -RD -n$skip
  mv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_xr3d.mat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"_corrs.mat
  mv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_xr3d.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"_corrs.dat
  mv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_xr3d.ddat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"_corrs.ddat
  mv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_xr3d.rdat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"_corrs.rdat
  nifti_4dfp -n "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i"_rmsp_faln_dbnd_xr3d.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/corr_data"$i".nii
  gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/corr_data"$i".nii
  FSLMERGESTRING=`echo "$FSLMERGESTRING"" ""$WORKINGDATAPATH""/""$fcMRIImageFolder""/corr_data""$i"".nii.gz"`
  i=`echo "$i + 1" | bc`
done
rm "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data*.4dfp.* "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data*.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/runs.lst
fslmerge -t "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data $FSLMERGESTRING
################################################################################################################################################################
#End AviToolsSection

#Process Field Map and Apply It
fslmaths "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude1.nii.gz -add "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude2.nii.gz -div 2 "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude.nii.gz #Create average magnitude image from two echo times, Comment Out for 7T
bet "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude.nii.gz "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain.nii.gz -f .35 -m #Brain extract the magnitude image
fslmaths "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMapOrig.nii.gz -div 4096 -mul 3.14159265 -sub 3.14159265 -mas "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_Wrapped.nii.gz -odt float #Rescale Phase Image
prelude -a "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude.nii.gz -p "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_Wrapped.nii.gz -m "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain.nii.gz -o "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_UnWrapped.nii.gz #Unwrap phase image
fslmaths "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_UnWrapped.nii.gz -div $TE -mas "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap #Create field map from phase image
FieldMapMean=`fslstats "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap -M` #Determine if there is a non-zero field map mean (i.e. a bulk translation)
fslmaths "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap -sub $FieldMapMean -mas "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain.nii.gz "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap #Remove non-zero field map mean to avoid bulk translation
fugue --loadfmap="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap --smooth3=$FieldMapSmoothing --despike --despikethreshold=2.1 --savefmap="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_s"$FieldMapSmoothing" #Regularize field map
fugue -v -i "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_s"$FieldMapSmoothing".nii.gz -w "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain_warpped #Warp the magnitude image according to the expected EPI distortion

fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data -Tmean "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data_mean
bet "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data_mean.nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data_mean_brain -m -f .25 #Brain extract the first volume
flirt -dof 6 -in "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain_warpped.nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data_mean_brain.nii.gz -out "$WORKINGDATAPATH"/"$FieldMapImageFolder"/Magnitude_brain_warpped_2_motion_corr_data_mean_brain -omat "$WORKINGDATAPATH"/"$FieldMapImageFolder"/fieldmap2fMRI.mat #Register the warped magnitude image to the first volume and output an affine transformation matrix
flirt -in "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_s"$FieldMapSmoothing".nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data_mean_brain -applyxfm -init "$WORKINGDATAPATH"/"$FieldMapImageFolder"/fieldmap2fMRI.mat -out "$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_s"$FieldMapSmoothing"_2_motion_corr_data_mean_brain #Apply affine transformation matrix to field map
fugue -v -i "$WORKINGDATAPATH"/"$fcMRIImageFolder"/motion_corr_data.nii.gz --icorr --unwarpdir="$UnwarpDir" --dwell=$DwellTime --loadfmap="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_s"$FieldMapSmoothing"_2_motion_corr_data_mean_brain.nii.gz -u "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data.nii.gz #Undistort fMRI data with field map

fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data.nii.gz -Tmean "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii.gz

#Convert Field Map to general Warpfield 
fugue --loadfmap="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_s"$FieldMapSmoothing"_2_motion_corr_data_mean_brain.nii.gz --dwell=$DwellTime --saveshift="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_ShiftMap.nii.gz
convertwarp --ref="$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii.gz --shiftmap="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_ShiftMap.nii.gz --shiftdir="$UnwarpDir" --out="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_Warp.nii.gz

#Create Target Space (downsample of T1 that has been nonlinearly warped to MNI) and Move FreeSurfer Parcelation into that space
flirt -in "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject".nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject".nii.gz -applyisoxfm $FinalFcMRIResolution -out "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject""$FinalFcMRIResolution".nii.gz
flirt -interp nearestneighbour -in "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject".nii.gz -applyisoxfm "$FinalFcMRIResolution" -out "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz 
flirt -in "$WORKINGDATAPATH"/ForFreeSurfer/brain.finalsurfs.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject".nii.gz -applyisoxfm "$FinalFcMRIResolution" -out "$WORKINGDATAPATH"/ForFreeSurfer/brain.finalsurfs."$FinalFcMRIResolution".nii.gz

#AviToolsSection: Register BOLD to T1 through T2, Apply T4 to 4DFP data to check Registration, Convert T4 to FSL FLIRT format
################################################################################################################################################################
flirt -dof 6 -in "$WORKINGDATAPATH"/T2/FullT2.nii.gz -ref "$WORKINGDATAPATH"/"$DataFolder"/T1StructSkull.nii.gz -out "$WORKINGDATAPATH"/T2/FullT22T1StructSkull.nii.gz
cp "$WORKINGDATAPATH"/"$DataFolder"/T1StructSkull.nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.nii.gz
flirt -in "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.nii.gz -ref "$CommonFolder"/WashUAtlas/TRIO_Y_NDC_111.nii -applyxfm -init "$CommonFolder"/WashUAtlas/MNI27112B.mat -out "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull_7112B.nii.gz
cp "$WORKINGDATAPATH"/T2/AlexT2_1.nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T2StructSkull.nii.gz
for file in "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T2StructSkull "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull_7112B ; do
  gunzip "$file".nii.gz
  nifti_4dfp -4 "$file".nii "$file".4dfp.ifh
  gzip -f "$file".nii
done
DIR=`pwd`
cd "$WORKINGDATAPATH"/"$fcMRIImageFolder"
epi2t2w2mpr2atl2_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T2StructSkull "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull -T"$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull_7112B 
cd $DIR
t4img_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean_to_T1StructSkull_t4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean2T1StructSkull -O"$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull
nifti_4dfp -n "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean2T1StructSkull.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean2T1StructSkull.nii
gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean2T1StructSkull.nii
aff_conv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean_to_T1StructSkull_t4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean_to_T1StructSkull_worldmat 4w
gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii.gz
gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.nii.gz
aff_conv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean_to_T1StructSkull_worldmat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI2str.mat wf
gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.nii
################################################################################################################################################################
#End AviToolsSection

#Apply FLIRT affine to check Registration
flirt -in "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii.gz -ref "$WORKINGDATAPATH"/"$fcMRIImageFolder"/T1StructSkull.nii.gz -applyxfm -init "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI2str.mat -out "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean2T1StructSkull_flirt.nii.gz
convert_xfm -omat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/str2fcMRI.mat -inverse "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI2str.mat
cp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI2str.mat "$WORKINGDATAPATH"/"$DataFolder"/xfms/fcMRI2str.mat 
cp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/str2fcMRI.mat "$WORKINGDATAPATH"/"$DataFolder"/xfms/str2fcMRI.mat

#Convert xr3d matricies, Concatinate Transforms, and Apply One step resampling with applywarp spline interpolation
i=1
FullMergeSTRING=""
while [ $i -le $NumRuns ] ; do
  function ResampleInParalell {
  NumFrames=`fslval "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i".nii.gz dim4`
  NumLeft=`echo "$NumFrames - $skip" | bc`
  mkdir "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"
  mkdir "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms
  mkdir "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/prevols
  mkdir "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/postvols
  fslsplit "$WORKINGDATAPATH"/"$fcMRIImageFolder"/data"$i".nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/prevols/vol -t
  k=0
  HEAD="-2"
  FrameMergeSTRING=""
  while [ $k -lt $NumFrames ] ; do
    HEAD=`echo "7 + $HEAD" | bc`
    cat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"_corrs.mat | head -$HEAD | tail -4 > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/xr3d"$k".mat
    aff_conv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/xr3d"$k".mat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/w"$k".mat xw
    aff_conv "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/w"$k".mat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/f"$k".mat wf
    convertwarp --premat="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/f"$k".mat --warp1="$WORKINGDATAPATH"/"$FieldMapImageFolder"/FieldMap_Warp.nii.gz --postmat="$WORKINGDATAPATH"/"$DataFolder"/xfms/fcMRI2str.mat --ref="$WORKINGDATAPATH"/ForFreeSurfer/"$Subject""$FinalFcMRIResolution".nii.gz --out="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/"$k".nii.gz
    convertwarp --warp1="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/"$k".nii.gz --warp2="$WORKINGDATAPATH"/"$DataFolder"/xfms/str2standard.nii.gz --ref="$WORKINGDATAPATH"/ForFreeSurfer/"$Subject""$FinalFcMRIResolution".nii.gz --out="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/Final_"$k".nii.gz
    applywarp --interp=spline --in="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/prevols/vol`zeropad $k 4`.nii.gz --ref="$WORKINGDATAPATH"/ForFreeSurfer/"$Subject""$FinalFcMRIResolution".nii.gz --warp="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/xfms/Final_"$k".nii.gz --out="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"/postvols/vol"$k".nii.gz
    FrameMergeSTRING=`echo "$FrameMergeSTRING""$WORKINGDATAPATH""/""$fcMRIImageFolder""/MotionCorrection/data""$i""/postvols/vol""$k"".nii.gz "`
    k=`echo "$k + 1" | bc`
  done
  fslmerge -t "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".nii.gz $FrameMergeSTRING
  }
  ResampleInParalell &
  #rm -r "$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"
  FullMergeSTRING=`echo "$FullMergeSTRING""$WORKINGDATAPATH""/""$fcMRIImageFolder""/fcMRI""$i"".nii.gz "`
  i=`echo "$i + 1" | bc`
done
wait
gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/undistorted_data_mean.nii
fslmerge -t "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs.nii.gz $FullMergeSTRING
fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs.nii.gz -Tmean "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_mean.nii.gz
fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_mean.nii.gz -abs -thr 1 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_mean_mask.nii.gz
rm "$WORKINGDATAPATH"/"$fcMRIImageFolder"/*.4dfp.* 
#End Generic fMRI Preprocessing

#Begin fcMRI Preprocessing
#AviToolsSection: 
################################################################################################################################################################
regrOutput="$WORKINGDATAPATH"/"$fcMRIImageFolder"/movement_regressor.dat
if [ -e $regrOutput ] ; then
  rm $regrOutput
  touch $regrOutput
else
  touch $regrOutput
fi
MergeSTRING=""
format=""
i=1
while [ $i -le $NumRuns ] ; do
  numframes=`fslval "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".nii.gz dim4`
  numtoinclude=`echo $numframes - $skip | bc`
  format=`echo "$format""$skip""x""$numtoinclude""+"`
  gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".nii.gz
  nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".4dfp.ifh
  gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".nii
  bandpass_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i".4dfp.ifh $TR_vol -bl"$bandpasslow" -bh"$bandpasshigh" -ol1 -oh2 -n${skip}
  nifti_4dfp -n "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i"_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i"_bpss.nii
  gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i"_bpss.nii
  F="$WORKINGDATAPATH"/"$fcMRIImageFolder"/MotionCorrection/data"$i"_corrs
  out="$WORKINGDATAPATH"/"$fcMRIImageFolder"/mov_regressor.dat
  if [ -e $out ] ; then
    rm $out
    touch $out
  else
    touch $out
  fi
  awk '$1!~/#/{for (i = 2; i <= 7; i++) printf ("%10s", $i); printf ( "\n" );}' $F.rdat > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/temp.rdat
  awk '$1!~/#/{for (i = 2; i <= 7; i++) printf ("%10s", $i); printf ( "\n" );}' $F.ddat > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/temp.ddat
  paste "$WORKINGDATAPATH"/"$fcMRIImageFolder"/temp.rdat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/temp.ddat > $out
  rm "$WORKINGDATAPATH"/"$fcMRIImageFolder"/temp.rdat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/temp.ddat
  cat $out | gawk -f $RELEASE/trendout.awk >> $regrOutput
  rm $out
  MergeSTRING=`echo "$MergeSTRING""$WORKINGDATAPATH""/""$fcMRIImageFolder""/fcMRI""$i""_bpss.nii.gz "`
  i=`echo "$i + 1" | bc`
done
fslmerge -t "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.nii.gz $MergeSTRING
gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.nii.gz
nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh
gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.nii

#Generate Whole Brain Regressor
fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz -bin "$WORKINGDATAPATH"/ForFreeSurfer/WholeBrain."$FinalFcMRIResolution".nii.gz
cp "$WORKINGDATAPATH"/ForFreeSurfer/WholeBrain."$FinalFcMRIResolution".nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.nii.gz
gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.nii.gz
nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.4dfp.ifh
gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.nii

#fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz -thr 5001 -uthr 5002 -bin "$WORKINGDATAPATH"/"$fcMRIImageFolder"/CoreWhiteMatter.nii.gz
#gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/CoreWhiteMatter.nii.gz
#nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/CoreWhiteMatter.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/CoreWhiteMatter.4dfp.ifh
#gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/CoreWhiteMatter.nii

#fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz -thr 4 -uthr 4 -bin "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LeftLateralVentricle.nii.gz
#fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz -thr 43 -uthr 43 -bin "$WORKINGDATAPATH"/"$fcMRIImageFolder"/RightLateralVentricle.nii.gz
#fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LeftLateralVentricle.nii.gz -add "$WORKINGDATAPATH"/"$fcMRIImageFolder"/RightLateralVentricle.nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LateralVentricles.nii.gz
#gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LateralVentricles.nii.gz
#nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LateralVentricles.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LateralVentricles.4dfp.ifh
#gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LateralVentricles.nii

qnt_4dfp -f$format -s -d "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.dat #Whole Brain
#qnt_4dfp -f$format -s -d "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/LateralVentricles.4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/Vent_regressor_mean_and_dt.dat #Lateral Ventricles
#qnt_4dfp -f$format -s -d "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/CoreWhiteMatter.4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WM_regressor_mean_and_dt.dat #White Matter

#paste ${regrOutput} "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WB_regressor_mean_and_dt.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/Vent_regressor_mean_and_dt.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WM_regressor_mean_and_dt.dat > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/All_nuisance_regressors.dat

#Loop Through ROIs to Generate Subcortical Regions
ROINameSTRING="L_Cerebellum_ROI R_Cerebellum_ROI L_Thalamus_ROI R_Thalamus_ROI L_Caudate_ROI R_Caudate_ROI L_Putamen_ROI R_Putamen_ROI L_Pallidum_ROI R_Pallidum_ROI BrainStem_ROI L_Hippocampus_ROI R_Hippocampus_ROI L_Amygdala_ROI R_Amygdala_ROI L_Accumbens_ROI R_Accumbens_ROI L_VentralDC_ROI R_VentralDC_ROI"
FreeSurferNumberSTRING="8 47 10 49 11 50 12 51 13 52 16 17 53 18 54 26 58 28 60"
AddSTRING=""
i=1
for ROI in $ROINameSTRING ; do
  FreeSurferNumber=`echo "$FreeSurferNumberSTRING" | cut -d " " -f $i`
  fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz -thr $FreeSurferNumber -uthr $FreeSurferNumber -bin "$WORKINGDATAPATH"/ForFreeSurfer/ROIs/"$ROI"."$FinalFcMRIResolution".nii.gz
  AddSTRING=`echo "$AddSTRING"" -add ""$WORKINGDATAPATH""/ForFreeSurfer/ROIs/""$ROI"".""$FinalFcMRIResolution"".nii.gz"`
  i=`echo "$i + 1" | bc`
done
fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/Midthickness."$FinalFcMRIResolution".nii.gz $AddSTRING -bin "$WORKINGDATAPATH"/ForFreeSurfer/GreyMatterVoxels."$FinalFcMRIResolution".nii.gz
fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/GreyMatterVoxels."$FinalFcMRIResolution".nii.gz $DilationOfGreyMatter -bin "$WORKINGDATAPATH"/"$fcMRIImageFolder"/UnsafeVoxels.nii.gz

#Generate Unparcellated Regressor
fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/brain.finalsurfs."$FinalFcMRIResolution".nii.gz -bin -sub "$WORKINGDATAPATH"/ForFreeSurfer/WholeBrain."$FinalFcMRIResolution".nii.gz -sub "$WORKINGDATAPATH"/"$fcMRIImageFolder"/UnsafeVoxels.nii.gz -thr 0 -bin -mas "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_mean_mask.nii.gz "$WORKINGDATAPATH"/ForFreeSurfer/NonParcelledSafe."$FinalFcMRIResolution".nii.gz
DIMs=`fslstats "$WORKINGDATAPATH"/ForFreeSurfer/NonParcelledSafe."$FinalFcMRIResolution".nii.gz -w`
xStart=`echo $DIMs | cut -d " " -f 1`
xRun=`echo $DIMs | cut -d " " -f 2`
yStart=`echo $DIMs | cut -d " " -f 3`
yRun=`echo $DIMs | cut -d " " -f 4`
zStart=`echo $DIMs | cut -d " " -f 5`
zRun=`echo $DIMs | cut -d " " -f 6`
xLimit=`echo "($xRun / $EdgeSizeOfNonParcellatedROIs) + 1" | bc | awk '{print int($1+0.5)}'` #Working Here
xLimit=`echo "($xLimit * $EdgeSizeOfNonParcellatedROIs) + $xStart" | bc` 
yLimit=`echo "($yRun / $EdgeSizeOfNonParcellatedROIs) + 1" | bc | awk '{print int($1+0.5)}'` #Working Here
yLimit=`echo "($yLimit * $EdgeSizeOfNonParcellatedROIs) + $yStart" | bc` 
zLimit=`echo "($zRun / $EdgeSizeOfNonParcellatedROIs) + 1" | bc | awk '{print int($1+0.5)}'` #Working Here
zLimit=`echo "($zLimit * $EdgeSizeOfNonParcellatedROIs) + $zStart" | bc` 

cp "$WORKINGDATAPATH"/ForFreeSurfer/NonParcelledSafe."$FinalFcMRIResolution".nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz
mkdir "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs
AddSTRING=""
PasteSTRING=""
i=1
z="$zStart"
while [ $z -lt $zLimit ] ; do
  y="$yStart"
  while [ $y -lt $yLimit ] ; do
    x="$xStart"
    while [ $x -lt $xLimit ] ; do
      #fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz -roi $x $EdgeSizeOfNonParcellatedROIs $y $EdgeSizeOfNonParcellatedROIs $z $EdgeSizeOfNonParcellatedROIs 0 1 -mul $i "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i"
      #AddSTRING=`echo "$AddSTRING"" -add ""$WORKINGDATAPATH""/""$fcMRIImageFolder""/NonParcelled/""$i"`
      fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz -roi $x $EdgeSizeOfNonParcellatedROIs $y $EdgeSizeOfNonParcellatedROIs $z $EdgeSizeOfNonParcellatedROIs 0 1 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i"
      ROISize=`fslstats "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i" -V | cut -d " " -f 1`
      if [ $ROISize -ge $MinROISize ] ; then
        gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".nii.gz
        nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".4dfp.ifh
        gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".nii
        #qnt_4dfp -f$format -s -d "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".dat #Whole Brain
        qnt_4dfp -f$format -s "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".4dfp.ifh | awk '$1!~/#/{printf("%10.4f\n", $2)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledROIs/"$i".dat #Whole Brain
        PasteSTRING=`echo "$PasteSTRING"" ""$WORKINGDATAPATH""/""$fcMRIImageFolder""/NonParcelledROIs/""$i"".dat"`
        AddSTRING=`echo "$AddSTRING"" -add ""$WORKINGDATAPATH""/""$fcMRIImageFolder""/NonParcelledROIs/""$i"`
        i=`echo "$i + 1" | bc`
      fi
      x=`echo "$x + $EdgeSizeOfNonParcellatedROIs" | bc`
    done
    y=`echo "$y + $EdgeSizeOfNonParcellatedROIs" | bc`
  done
  z=`echo "$z + $EdgeSizeOfNonParcellatedROIs" | bc`
done

fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz -sub "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz $AddSTRING "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.nii.gz
#cp "$WORKINGDATAPATH"/ForFreeSurfer/NonParcelledSafe."$FinalFcMRIResolution".nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz
#gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii.gz
#nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.4dfp.ifh
#gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.nii
#qnt_4dfp -f$format -s -d "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.dat #Whole Brain
#gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.nii.gz
#nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.4dfp.ifh
#gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.nii
#qntm_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.dat
paste $PasteSTRING > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeandROIs.dat

#Loop Through ROIs to generate Parcellated Regressors
RegressorNameSTRING="L_LateralVentricle L_InfLateralVentricle R_LateralVentricle R_InfLateralVentricle L_CoreWhiteMatter R_CoreWhiteMatter ThirdVentricle FourthVentricle ThirdVentricleCSF L_ChoroidPlexus R_ChoroidPlexus L_CerebellumWhiteMatter R_CerebellumWhiteMatter"
FreeSurferNumberSTRING="4 5 43 44 5001 5002 14 15 24 31 63 7 46"
PasteSTRING=""
AddSTRING=""
i=1
for Regressor in $RegressorNameSTRING ; do
  FreeSurferNumber=`echo "$FreeSurferNumberSTRING" | cut -d " " -f $i`
  fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/wmparc.2009."$FinalFcMRIResolution".nii.gz -thr $FreeSurferNumber -uthr $FreeSurferNumber -bin -sub "$WORKINGDATAPATH"/"$fcMRIImageFolder"/UnsafeVoxels.nii.gz -thr 0 -bin "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".nii.gz
  RegressorVolume=`fslstats "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".nii.gz -V | cut -d " " -f 1 | cut -d "." -f 1`
  if [ ! $RegressorVolume -eq 0 ] ; then
    gunzip "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".nii.gz
    nifti_4dfp -4 "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".nii "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".4dfp.ifh
    gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".nii
    #qnt_4dfp -f$format -s -d "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".4dfp.ifh | awk '$1!~/#/{printf("%10.4f%10.4f\n", $2, $3)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".dat
    qnt_4dfp -f$format -s "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".4dfp.ifh | awk '$1!~/#/{printf("%10.4f\n", $2)}' > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$Regressor".dat
    PasteSTRING=`echo "$PasteSTRING""$WORKINGDATAPATH""/""$fcMRIImageFolder""/""$Regressor"".dat "`
    AddSTRING=`echo "$AddSTRING"" -add ""$WORKINGDATAPATH""/""$fcMRIImageFolder""/""$Regressor"".nii.gz"`
  fi
  i=`echo "$i + 1" | bc`
done
fslmaths "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeROIs.nii.gz $AddSTRING -bin "$WORKINGDATAPATH"/"$fcMRIImageFolder"/AllRegressors.nii.gz
#paste ${regrOutput} "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafe.dat $PasteSTRING > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/All_nuisance_regressors.dat
paste ${regrOutput} "$WORKINGDATAPATH"/"$fcMRIImageFolder"/WholeBrain.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/NonParcelledSafeandROIs.dat $PasteSTRING > "$WORKINGDATAPATH"/"$fcMRIImageFolder"/All_nuisance_regressors.dat
glm_4dfp $format "$WORKINGDATAPATH"/"$fcMRIImageFolder"/All_nuisance_regressors.dat "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss.4dfp.ifh -rnresid
nifti_4dfp -n "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid.4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid.nii
gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid.nii
if [ $blur -gt "0" ] ; then
  blurr=`echo "$blur * 10" | bc | awk '{print int($1+0.5)}'` 
  blurr=`echo "_g""$blurr"`
  gauss_4dfp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid.4dfp.ifh $blur
  nifti_4dfp -n "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid"$blurr".4dfp.ifh "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid"$blurr".nii
  gzip -f "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid"$blurr".nii
fi

rm "$WORKINGDATAPATH"/"$fcMRIImageFolder"/*.4dfp.* 
################################################################################################################################################################
#End AviToolsSection

MergeSTRING=""
i=1
start=`echo "$skip - 1" | bc`
if [ $start -lt 0 ] ; then
  start=0
fi
length=`echo "$numframes - $skip" | bc`
while [ $i -le $NumRuns ] ; do
  echo $start
  fslroi "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRIs_bpss_nresid"$blurr".nii.gz "$WORKINGDATAPATH"/"$fcMRIImageFolder"/fcMRI"$i"_skip.nii.gz $start $length
  MergeSTRING=`echo "$MergeSTRING""$WORKINGDATAPATH""/""$fcMRIImageFolder""/fcMRI""$i""_skip.nii.gz "`
  start=`echo "$start + $numframes" | bc` 
  i=`echo "$i + 1" | bc`
done
fslmerge -t "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$NameOffcMRI".nii.gz $MergeSTRING
cp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/"$NameOffcMRI".nii.gz "$WORKINGDATAPATH"/data/"$NameOffcMRI".nii.gz
fslmaths "$WORKINGDATAPATH"/data/"$NameOffcMRI".nii.gz -Tstd "$WORKINGDATAPATH"/data/"$NameOffcMRI"_std.nii.gz
cp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/AllRegressors.nii.gz "$WORKINGDATAPATH"/data/AllRegressors_"$NameOffcMRI".nii.gz
cp "$WORKINGDATAPATH"/"$fcMRIImageFolder"/UnsafeVoxels.nii.gz "$WORKINGDATAPATH"/data/UnsafeVoxels_"$NameOffcMRI".nii.gz

