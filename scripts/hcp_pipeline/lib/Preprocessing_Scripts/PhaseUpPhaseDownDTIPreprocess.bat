WORKINGDATAPATH="/media/2TBB/Connectome_Project/mb_11_13_09"
FreeSurferName="Minn_mb1.nii.gz"

#Do intitial DTI preprocessing including: motion correction, averaging, and distortion correction
#Output: data.nii.gz, the raw corrected DTI data.
function Preprocess_DTI {
echo "Preprocessing DTI"
for Phase in up dn ; do
  #function Preprocess_DTI_Routine {
  #Phase="$1"
  #if [ $Multib0 = "Y" ] ; then 
  #  fslroi "$WORKINGDATAPATH"/DTI/data"$Phase" "$WORKINGDATAPATH"/DTI/b0"$Phase"5 0 1 
  #  fslroi "$WORKINGDATAPATH"/DTI/data"$Phase" "$WORKINGDATAPATH"/DTI/Diff"$Phase" 1 60
  #  i="1"
  #  while [ $i -le 5 ] ; do
  #    flirt -in "$WORKINGDATAPATH"/DTI/b0"$Phase""$i" -dof 6 -ref "$WORKINGDATAPATH"/DTI/b0"$Phase"1 -out "$WORKINGDATAPATH"/DTI/b0"$Phase""$i"_to_b0"$Phase"1
  #    i=`echo "$i + 1" | bc`
  #  done
  #  fslmaths "$WORKINGDATAPATH"/DTI/b0"$Phase""1"_to_b0"$Phase"1 -add "$WORKINGDATAPATH"/DTI/b0"$Phase""2"_to_b0"$Phase"1 -add "$WORKINGDATAPATH"/DTI/b0"$Phase""3"_to_b0"$Phase"1 -add "$WORKINGDATAPATH"/DTI/b0"$Phase""4"_to_b0"$Phase"1 -add "$WORKINGDATAPATH"/DTI/b0"$Phase""5"_to_b0"$Phase"1 -div 5 "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr
  #  fslmerge -a "$WORKINGDATAPATH"/DTI/data"$Phase"_motion "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr "$WORKINGDATAPATH"/DTI/Diff"$Phase"
  #elif [ $Multib0 = "N" ] ; then
  #  fslroi "$WORKINGDATAPATH"/DTI/data"$Phase" "$WORKINGDATAPATH"/DTI/data"$Phase"_motion 0 61
  #  fslroi "$WORKINGDATAPATH"/DTI/data"$Phase" "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr.nii.gz 0 1 
  #fi

  #mkdir "$WORKINGDATAPATH"/DTI/"$Phase"
  #cd "$WORKINGDATAPATH"/DTI/"$Phase"
  #bet "$WORKINGDATAPATH"/DTI/data"$Phase"_motion "$WORKINGDATAPATH"/DTI/data"$Phase"_motion_bet -F
  #bet "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr_brain -m
  #fslmaths "$WORKINGDATAPATH"/DTI/data"$Phase"_motion -mas "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr_brain_mask "$WORKINGDATAPATH"/DTI/"$Phase"/data"$Phase"_motion_bet
  #input1="$WORKINGDATAPATH"/DTI/data"$Phase"_motion_bet
  #input2="$WORKINGDATAPATH"/DTI/data"$Phase"_motion
  #output="$WORKINGDATAPATH"/DTI/data"$Phase"_proc

  #fslroi $input1 $output 0 1

  #fslsplit $input1
  #full_list=`${FSLDIR}/bin/imglob -oneperimage vol????.*`

  #for i in $full_list ; do
    #echo registering $i
    #im=`echo $i | sed s/.nii.gz//g`
    #${FSLDIR}/bin/flirt -in $i -ref $output -nosearch -omat $im.mat
  #done

  #fslroi $input2 $output 0 1

  #fslsplit $input2
  #full_list=`${FSLDIR}/bin/imglob -oneperimage vol????.*`
  #for i in $full_list ; do
    #echo transforming $i
    #im=`echo $i | sed s/.nii.gz//g`
    #${FSLDIR}/bin/flirt -in $i -ref $output -applyxfm -init $im.mat -o $i -paddingsize 1
  #done
  #fslmerge -t $output $full_list

  #eddy_correct "$WORKINGDATAPATH"/DTI/data"$Phase"_motion_bet "$WORKINGDATAPATH"/DTI/data"$Phase"_proc.nii.gz 0

  #cd "$WORKINGDATAPATH"
  #rm -r "$WORKINGDATAPATH"/DTI/"$Phase"
  #rsync -aq -e 'ssh -p 22' --exclude="" "$WORKINGDATAPATH"/DTI/data"$Phase"_proc.nii.gz  mglasser@bitc.bme.emory.edu:/data/home/mglasser/DistortionCorrectionWorkingDirII/
  #rsync -aq -e 'ssh -p 22' --exclude="" "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr.nii.gz  mglasser@bitc.bme.emory.edu:/data/home/mglasser/DistortionCorrectionWorkingDirII/
  #touch "$WORKINGDATAPATH"/DTI/"$Phase".txt
  #}
  #Preprocess_DTI_Routine $Phase &
  fslroi "$WORKINGDATAPATH"/DTI/data1"$Phase".nii.gz "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr.nii.gz 0 1 #Extract the first b=0 volume
  if [ ! -e "$WORKINGDATAPATH"/DTI/data"$Phase"_proc.nii.gz ] ; then
    eddy_correct_highb "$WORKINGDATAPATH"/DTI/data1"$Phase".nii.gz "$WORKINGDATAPATH"/DTI/data"$Phase"_proc.nii.gz 4 9 "$WORKINGDATAPATH"/DTI/bvals "$WORKINGDATAPATH"/DTI/bvecs #Correct timeseries for motion using interleaved b0 images
  fi
  
  #bet "$WORKINGDATAPATH"/DTI/nodif"$Phase".nii.gz "$WORKINGDATAPATH"/DTI/nodif"$Phase"_brain -m -f .25 #Brain extract the b=0 image
  rsync -aq -e 'ssh -p 22' --exclude="" "$WORKINGDATAPATH"/DTI/data"$Phase"_proc.nii.gz  mglasser@bitc.bme.emory.edu:/data/home/mglasser/DistortionCorrectionWorkingDirII/
  rsync -aq -e 'ssh -p 22' --exclude="" "$WORKINGDATAPATH"/DTI/b0"$Phase"_motion_corr.nii.gz  mglasser@bitc.bme.emory.edu:/data/home/mglasser/DistortionCorrectionWorkingDirII/
done  

#while [[ ! -e "$WORKINGDATAPATH"/DTI/up.txt  || ! -e "$WORKINGDATAPATH"/DTI/dn.txt ]] ; do
  #sleep 5
#done
#rm "$WORKINGDATAPATH"/DTI/up.txt
#rm "$WORKINGDATAPATH"/DTI/dn.txt
ssh mglasser@bitc.bme.emory.edu /data/home/mglasser/DistortionCorrectionBatchSchedulerHumanMGC.sh
rsync -aq -e 'ssh -p 22' mglasser@bitc.bme.emory.edu:/data/home/mglasser/DistortionCorrectionWorkingDirII/* "$WORKINGDATAPATH"/data/
#ssh mglasser@bitc.bme.emory.edu rm /data/home/mglasser/DistortionCorrectionWorkingDirII/*
echo "DTI Preprocessing Done"
}

Preprocess_DTI

#This function is non-functional...
#Calculate the normalized standard deviation of the diffusion weighted images
function Calculate_StandDev {
DiffusionWeightedVolumes=diff
fslroi "$WORKINGDATAPATH"/data/data "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes" 1 60
max=`fslstats "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes" -R | cut -d " " -f 2`
fslmaths "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes" -div $max -mul 100 "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes"_Normalized -odt float
fslmaths "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes"_Normalized -Tstd "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes"_Normalized_StandDev
rm "$WORKINGDATAPATH"/data/diff.nii.gz
rm "$WORKINGDATAPATH"/data/"$DiffusionWeightedVolumes"_Normalized.nii.gz
touch "$WORKINGDATAPATH"/data/stddevdone.txt
}

##Need to put xfms into ForFreeSurfer
##cp "$WORKINGDATAPATH"/DTI/data"$Phase"_corr.nii.gz "$WORKINGDATAPATH"/DTI/data"$Phase".nii.gz
#cp "$WORKINGDATAPATH"/DTI/data"$Phase".nii.gz "$WORKINGDATAPATH"/data/data.nii.gz
cp "$WORKINGDATAPATH"/DTI/bvecs "$WORKINGDATAPATH"/data/bvecs
cp "$WORKINGDATAPATH"/DTI/bvals "$WORKINGDATAPATH"/data/bvals
##cp "$WORKINGDATAPATH"/T1/CutFOVT1.nii.gz "$WORKINGDATAPATH"/data/CutFOVT1.nii.gz
fslroi "$WORKINGDATAPATH"/data/data.nii.gz "$WORKINGDATAPATH"/data/nodif 0 1
bet "$WORKINGDATAPATH"/data/nodif "$WORKINGDATAPATH"/data/nodif_brain -m -f .3
dtifit -k "$WORKINGDATAPATH"/data/data.nii.gz -o "$WORKINGDATAPATH"/data/data -m "$WORKINGDATAPATH"/data/nodif_brain_mask -r "$WORKINGDATAPATH"/data/bvecs -b "$WORKINGDATAPATH"/data/bvals
##bet "$WORKINGDATAPATH"/data/CutFOVT1.nii.gz "$WORKINGDATAPATH"/data/CutFOVT1_brain.nii.gz -f .4
##flirt -dof 6 -interp sinc -sincwindow hanning -sincwidth 7 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/data/CutFOVT1_brain.nii.gz -omat "$WORKINGDATAPATH"/data/xfms/diff2str.mat -out "$WORKINGDATAPATH"/data/data_FA2CutFOVT1_brain.nii.gz
#flirt -dof 6 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brainmask -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2fs.mat
#convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/fs2diff.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2fs.mat
bet "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName" "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -f 0.4
flirt -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/ForFreeSurfer/"$FreeSurferName"_brain.nii.gz -out "$WORKINGDATAPATH"/data/data_FA2"$FreeSurferName".nii.gz -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
convert_xfm -omat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -inverse "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat


flirt -interp nearestneighbour -in "$WORKINGDATAPATH"/ForFreeSurfer/wmparc_mask.nii.gz -ref "$WORKINGDATAPATH"/data/data_FA.nii.gz -applyxfm -init "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat -out "$WORKINGDATAPATH"/data/nodif_brain_mask
fslmaths "$WORKINGDATAPATH"/data/nodif_brain_mask -bin -dilD "$WORKINGDATAPATH"/data/nodif_brain_mask
caret_command -volume-fill-holes "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
dtifit -k "$WORKINGDATAPATH"/data/data.nii.gz -o "$WORKINGDATAPATH"/data/data -m "$WORKINGDATAPATH"/data/nodif_brain_mask -r "$WORKINGDATAPATH"/data/bvecs -b "$WORKINGDATAPATH"/data/bvals
flirt -interp sinc -sincwindow hanning -sincwidth 7 -in "$WORKINGDATAPATH"/data/data_FA.nii.gz -ref "$WORKINGDATAPATH"/data/T1Struct.nii.gz -omat "$WORKINGDATAPATH"/data/xfms/diff2standard.mat -out "$WORKINGDATAPATH"/data/data_FA2T1Struct.nii.gz
convert_xfm -omat "$WORKINGDATAPATH"/data/xfms/standard2diff.mat -inverse "$WORKINGDATAPATH"/data/xfms/diff2standard.mat
cp "$WORKINGDATAPATH"/data/xfms/diff2standard.mat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/diff2standard.mat
cp "$WORKINGDATAPATH"/data/xfms/standard2diff.mat "$WORKINGDATAPATH"/ForFreeSurfer/xfms/standard2diff.mat
fslcpgeom "$WORKINGDATAPATH"/data/data_FA.nii.gz "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz
fslswapdim "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz -x y z "$WORKINGDATAPATH"/data/nodif_brain_mask.nii.gz

