ParcelationSTRING="MARKOVMACAQUE26X83"
Path="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot"
DiffusionResultFolder="_FreeSurferWhiteMatter_Results_volume_pd3f"
fcMRIResultFolder="_fcMRI_Results_Day1"
CombinedResultFolder="_""$ParcelationSTRING"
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

echo "Creating Fake Files"
for Hemisphere in $HemisphereSTRING ; do
  echo "$ParcelationSTRING" > "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt
  echo "$ParcelationSTRING" > "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt
  Weighting=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/Intercept.txt`
  Kmeans=`cat "$Path"/ForFreeSurfer/Results/"$Hemisphere""$CombinedResultFolder"/kmeans.txt`
  kmeans="kmeans_init""$Kmeans""_fcMRI_fDTI_iDTI_avg_wt""$Weighting""_matrix2_3mmROIs_rho"
  matlab <<M_PROG
  make_parcellation_mat('${Path}','${Hemisphere}','${CombinedResultFolder}','${kmeans}');
M_PROG
done
echo "Files Created"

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

