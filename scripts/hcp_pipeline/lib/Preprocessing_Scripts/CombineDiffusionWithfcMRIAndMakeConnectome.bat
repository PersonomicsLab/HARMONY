Path="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot"
DiffusionResultFolder="_FreeSurferWhiteMatter_Results_volume_pd3f"
fcMRIResultFolder="_fcMRI_Results_Day1"
CombinedResultFolder="_fcMRIDay1_fDTI_iDTI_Combined"
Species="Human"
Subject="Glasser_Pilot"
AnatomicalToDiffMatrixName="standard2diffcut.mat"
fcMRIName="Day1_fcMRI_Preprocessed_Timecourse"
fcMRIGradName="fcMRI_Day1"
if [ ! -z $1 ] ; then
  HemisphereSTRING=$1
else
  HemisphereSTRING="L R"
fi
echo "Analyzing ""$HemisphereSTRING"

for Hemisphere in $HemisphereSTRING ; do
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder" ] ; then
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"
  fi
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/"$Hemisphere"_full_3mm_int_border.mat ] ; then
    cp "$Path"/FromAlex/"$Hemisphere"_full_3mm_int_border.mat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/"$Hemisphere"_full_3mm_int_border.mat
  fi  
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Midthickness_IJKfromXYZ_3mm.mat ] ; then
    cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$fcMRIResultFolder"/Midthickness_IJKfromXYZ_3mm.mat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Midthickness_IJKfromXYZ_3mm.mat
  fi  
done

echo "Finding the Appropriate Weighting for Combining fcMRI and Diffusion Correlation Maps"
matlab <<M_PROG
fcMRI_DTI_autoweight_and_combine('${Path}','${HemisphereSTRING}','${Subject}','${fcMRIResultFolder}','${DiffusionResultFolder}','${CombinedResultFolder}','${fcMRIGradName}');
M_PROG
echo "Autoweighting Done"

echo "Parcellating the Cortex Using Local Minima in the Gradients As a Starting Point"
for Hemisphere in $HemisphereSTRING ; do
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt ] ; then
    Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  else
    echo "Autoweight Failed To Converge"
    exit
  fi
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$DiffusionResultFolder"/IJKfromXYZ_3mmf_direct.mat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/IJKfromXYZ_3mm.mat
  gradient="fcMRI_fDTI_iDTI_avg_wt""$Weighting""_Borders.mat"
  data="fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho.mat"
  matlab <<M_PROG
  cluster_centers_finder_new_batch('${Path}','${Hemisphere}','${Subject}','${CombinedResultFolder}','${gradient}','${data}');
M_PROG
done
echo "Initial Parcellation Done"

echo "Forcing Cortical Areas to Be Contiguous"
for Hemisphere in $HemisphereSTRING ; do
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  data="fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho.mat"
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  kmeans="kmeans_init""$Kmeans""_fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho.mat"
  matlab <<M_PROG
  contiguousclust_batch('${Path}','${Hemisphere}','${CombinedResultFolder}','${Subject}','${kmeans}','${data}');
M_PROG
done
echo "Final Parcellation Complete"


echo "Creating Average Cluster Maps From the Data"
for Hemisphere in $HemisphereSTRING ; do
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  kmeans="kmeans_init""$Kmeans""_fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho.mat"
  matlab <<M_PROG
  Cluster_fdt_summer_new_batch('${Path}','${Hemisphere}','${Subject}','${fcMRIResultFolder}','${DiffusionResultFolder}','${CombinedResultFolder}','${kmeans}');
M_PROG
done
echo "Cluster Maps Created"

echo "Adding Subcortical Regions to the Parcellation"
flirt -interp nearestneighbour -in "$Path"/ForFreeSurfer/wmparc.nii.gz -ref "$Path"/ForFreeSurfer/"$Subject"3.nii.gz -applyxfm -out "$Path"/ForFreeSurfer/wmparc3.nii.gz
SubcorticalNameSTRING=("Thalamus Thalamus" "Caudate Caudate" "Putamen Putamen" "Pallidum Pallidum" "Hippocampus Hippocampus" "Amygdala Amgdala" "Accumbens Accumbens" "VentralDiencephelon VentralDiencephelon") #Names of Subcortical Targets ('"Left Right" "Left Right"')
FreeSurferNumberSTRING=("10 49" "11 50" "12 51" "13 52" "17 53" "18 54" "26 58" "28 60")
OurNumberSTRING=("1 1" "2 2" "3 3" "4 4" "5 5" "6 6" "7 7" "8 8")
for Hemisphere in $HemisphereSTRING ; do
  i=0
  fslmathsAddSTRING=""
  while [ $i -lt 8 ] ; do
    if [ $Hemisphere = "L" ] ; then
      j=1
    elif [ $Hemisphere = "R" ] ; then
      j=2
    fi
    FreeSurferNumber=`echo ${FreeSurferNumberSTRING[$i]} | cut -d " " -f $j`
    OurNumber=`echo ${OurNumberSTRING[$i]} | cut -d " " -f $j`
    SubcorticalName=`echo ${SubcorticalNameSTRING[$i]} | cut -d " " -f $j`
    fslmaths "$Path"/ForFreeSurfer/wmparc3.nii.gz -thr $FreeSurferNumber -uthr $FreeSurferNumber -bin -mul $OurNumber "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_"$SubcorticalName"
    fslmathsAddSTRING=`echo "$fslmathsAddSTRING"" -add ""$Path""/ForFreeSurfer/ROIs/""$Hemisphere""_""$SubcorticalName"`
    i=`echo "$i + 1" | bc`
  done
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  kmeans="kmeans_init""$Kmeans""_fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho.mat"
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.mat.nii.gz "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/finalcluster_midthickness_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.mat.nii.gz "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_midthickness_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz
  fslmaths "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz -add 0 -mas "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz $fslmathsAddSTRING "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz
  fslmaths "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_midthickness_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz -add 0 -mas "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_midthickness_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz $fslmathsAddSTRING "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_midthickness_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz
done
echo "SubCortical Regions Added"

echo "Running Tractography between the Regions"
for Hemisphere in $HemisphereSTRING ; do
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho/*_Results
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho/*_Results_pd
  fi
  NetworkTrackx.sh "$Path" ForFreeSurfer finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho $Hemisphere $AnatomicalToDiffMatrixName 25000 0.5 FreeSurferWhiteMatter 1
  Numclusters=`fslstats "$Path"/ForFreeSurfer/ROIs/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho.nii.gz -R | cut -d " " -f 2 | cut -d "." -f 1`
  Done="False"
  while [ $Done = "False" ] ; do
    i=1
    while [ $i -le $Numclusters ] ; do
      j=1
      while [ $j -le $Numclusters ] ; do
        if [ $i -eq $j ] ; then
          Done="True"
        else
          for distancecorrect in "" "_pd" ; do
            if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_finalcluster_kmeans_init"$Kmeans"_fcMRI_fDTI_iDTI_avg_wt"$Weighting"_matrix2_3mmROIs_rho/"$i"_Results"$distancecorrect"/1/seeds_to_"$j".nii.gz ] ; then
              Done="True"
            else
              Done="False"
            fi
            if [ $Done = "False" ] ; then
              break
            fi
          done
        fi
        j=`echo "$j + 1" | bc`
        if [ $Done = "False" ] ; then
          break
        fi        
      done
      i=`echo "$i + 1" | bc`
      if [ $Done = "False" ] ; then
        break
      fi
    done
    #echo $Done
  done
done
echo "Tractography Done"

echo "Creating Diffusion Connectome"
for Hemisphere in $HemisphereSTRING ; do
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  kmeans="finalcluster_kmeans_init""$Kmeans""_fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho"
  matlab <<M_PROG
  network_cluster_batch('${Path}','${Hemisphere}','${CombinedResultFolder}','${Subject}','${kmeans}');
M_PROG
done
echo "Diffusion Connectome Created"

echo "Creating fcMRI Connectome"
for Hemisphere in $HemisphereSTRING ; do
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  kmeans="kmeans_init""$Kmeans""_fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho"
  matlab <<M_PROG
  network_cluster_fMRI_new('${Path}','${Hemisphere}','${CombinedResultFolder}','${Subject}','${fcMRIName}','${kmeans}');
M_PROG
done
echo "fcMRI Connectome Created"

