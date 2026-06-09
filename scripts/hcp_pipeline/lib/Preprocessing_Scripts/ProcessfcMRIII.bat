Path="/media/1TB/Connectome_Project/ac_9_16_09"
ResultFolder="_fcMRI_Results"
fcMRIName="fcMRI_Preprocessed_Timecourse"
fcMRIGradName="fcMRI"
Species="Human"
Subject="Minn_ac1"

if [ ! -z $1 ] ; then
  HemisphereSTRING=$1
else
  HemisphereSTRING="L R"
fi
echo "Analyzing ""$HemisphereSTRING"


if [ ! -e "$Path"/FromAlex/"$fcMRIName".nii.gz ] ; then
  echo "fMRI Timecourse ""$Path""/FromAlex/""$fcMRIName"" Not Found!"
  exit
elif [ ! -e "$Path"/FromAlex/glm_atlas_mask_333_3.nii.gz ] ; then
  echo "fMRI BrainMask ""$Path""/FromAlex/glm_atlas_mask_333_3.nii.gz Not Found!"
  exit
elif [ ! -e "$Path"/FromAlex/Alex2ThreeMM.mat ] ; then
  echo "Alex333 to Standard333 transformation matrix ""$Path""/FromAlex/Alex2ThreeMM.mat Not Found!"
  exit
fi

echo "Converting fcMRI to Our Space"
flirt -in "$Path"/FromAlex/"$fcMRIName".nii.gz -ref "$Path"/ForFreeSurfer/"$Subject"3.nii.gz -applyxfm -init "$Path"/FromAlex/Alex2ThreeMM.mat -out "$Path"/FromAlex/"$fcMRIName"_3.nii.gz
echo "Conversion Done"

for Hemisphere in $HemisphereSTRING ; do
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder" ] ; then
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"
  fi  
done


#Kludge
echo "Converting from Border to Matlab"
for Hemisphere in $HemisphereSTRING ; do
  if [ $Hemisphere = "L" ] ; then
    HEMISPHERE="LEFT"
  elif [ $Hemisphere = "R" ] ; then
    HEMISPHERE="RIGHT"
  fi

  if [ ! -e "$Path"/FromAlex/ ] ; then
    mkdir "$Path"/FromAlex/
  fi

  caret_command -surface-border-unprojection "$Path"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$Path"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo /media/1TB/Connectome_Project/CommonFiles/PALS_"$Hemisphere"_full_3mm.borderproj "$Path"/FromAlex/"$Hemisphere"_full_3mm_Midthickness.border

  #Begin Code from Alex's Script
  input="$Hemisphere"_full_3mm_Midthickness.border
  outExt=.txt
  dir="$Path"/FromAlex/

  sed '/BeginHeader/,/EndHeader/d' $dir/$input > $dir/${input}.body

  awk ' /Grid/{print $3}' $dir/${input}.body > $dir/cc_temp_grid_coords

  cat $dir/${input}.body | awk ' {if (NF==6) {print $3,$4,$5}}' > $dir/cc_temp_volume_coords

  paste $dir/cc_temp_grid_coords $dir/cc_temp_volume_coords > $dir/cc_temp_$k$outExt
  sed -e 's/^[^>]*Grid_//' -e 's/_/ /g' $dir/cc_temp_$k$outExt | expand -t1 | sort -n > $dir/$input$outExt

  rm $dir/cc_temp*
  rm $dir/${input}.body
  #End Code from Alex's Script

  matlab <<M_PROG
  nodeatlas_maker_batch_mid('${Path}','${Hemisphere}');
M_PROG
done
echo "Conversion Done"

echo "Converting Grid from XYZ to IJK"
matlab <<M_PROG
xyz2ijk_new_batch_mid('${Path}','${Subject}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Grid Conversion Complete"

for Hemisphere in $HemisphereSTRING ; do
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2 ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2    
  fi
done

echo "Doing Functional connectivity"
matlab <<M_PROG
functional_connectivity_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}','${fcMRIName}');
M_PROG
echo "Functional Connectivity Done"

for Hemisphere in $HemisphereSTRING ; do
  NumVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2 | wc -l`
  echo "Smoothing ""$NumVoxels"" Voxels in the ""$Hemisphere"" Hemisphere"
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics    
  fi
  NumCores="16"
  k=1
  Step=`echo "$NumVoxels / $NumCores" | bc`
  Remainder=`echo "$NumVoxels % $NumCores" | bc`
  while [ $k -le $NumCores ] ; do
    VoxStart=`echo "(($k - 1) * $Step) + 1" | bc`
    VoxStop=`echo "$k * $Step" | bc`
    if [ $k -eq $NumCores ] ; then
      VoxStop=`echo "$VoxStop + $Remainder" | bc`
    fi
    cat <<EOM > ./"$Hemisphere"_k_equal_"$k".sh
#!/bin/bash

Path=\$1
Species=\$2
Subject=\$3
Hemisphere=\$4
VoxStart=\$5
VoxStop=\$6
ResultFolder=\$7
i=\$VoxStart
NumVoxels=\$VoxStop
while [ \$i -le \$NumVoxels ] ; do
  lsoutput=\`ls "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Voxels2/Voxel"\$i"__*.nii.gz\`
  File=\`expr match "\$lsoutput" '.*__\(.*\)\.nii\.gz'\`
  X=\`echo "\$File" | cut -d "_" -f 1\`
  Y=\`echo "\$File" | cut -d "_" -f 2\`
  Z=\`echo "\$File" | cut -d "_" -f 3\`
  if [ \$i -le 9 ] ; then
    Zeroes="0000"
  elif [[ \$i -ge 10 && \$i -le 99 ]] ; then
    Zeroes="000"
  elif [[ \$i -ge 100 && \$i -le 999 ]] ; then
    Zeroes="00"
  elif [[ \$i -ge 1000 && \$i -le 9999 ]] ; then
    Zeroes="0"
  elif [ \$i -ge 10000 ] ; then
    Zeroes=""
  fi
  caret_command -volume-map-to-surface "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".midthickness.Fiducial.coord "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".sphere.73730.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Metrics/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Metrics/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric METRIC_AVERAGE_NODES "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Voxels2/Voxel"\$i"__"\$X"_"\$Y"_"\$Z".nii.gz
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
    chmod +x ./"$Hemisphere"_k_equal_"$k".sh
    echo "Queing Voxels ""$VoxStart"" to ""$VoxStop"
    fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder
    k=`echo "$k + 1" | bc`
  done
  echo "fcMRI Metrics Complete"" in the ""$Hemisphere"" Hemisphere"
done

echo "Correlating Functional Connectivity"
matlab <<M_PROG
correlate_fcMRI_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Correlation Finished"


for Gradinputs in "fcMRI matrix2 rho $fcMRIGradName" ; do
  set -- $Gradinputs
  AlexPrefix=$1
  AlexMat=$2
  AlexdtiSuffix=$3
  GradientName=$4
  echo "Starting ""$GradientName"
  MakeGradients.sh $Path "$HemisphereSTRING" $ResultFolder Human $Subject midthickness $AlexPrefix $AlexMat $AlexdtiSuffix $GradientName 
done

for Hemisphere in $HemisphereSTRING ; do
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs
    mkdir -p "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs
  else
    mkdir -p "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs
  fi
done

echo "Converting from Matlab to Border"
matlab <<M_PROG
corr2border_converter_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Conversion Complete"

for Hemisphere in $HemisphereSTRING ; do
  NumVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs | wc -l`
  echo "Making fcMRI Corr Metrics of ""$NumVoxels"" Voxels"
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics
    mkdir -p "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics
  else
    mkdir -p "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics  
  fi
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs/Projs ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs/Projs
    mkdir -p "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs/Projs
  else
    mkdir -p "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs/Projs
  fi

  NumCores="16"
  k=1
  Step=`echo "$NumVoxels / $NumCores" | bc`
  Remainder=`echo "$NumVoxels % $NumCores" | bc`
  while [ $k -le $NumCores ] ; do
    VoxStart=`echo "(($k - 1) * $Step) + 1" | bc`
    VoxStop=`echo "$k * $Step" | bc`
    if [ $k -eq $NumCores ] ; then
      VoxStop=`echo "$VoxStop + $Remainder" | bc`
    fi
    cat <<EOM > "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/"$Hemisphere"_k_equal_"$k".sh
#!/bin/bash

Path=\$1
Species=\$2
Subject=\$3
Hemisphere=\$4
VoxStart=\$5
VoxStop=\$6
ResultFolder=\$7
i=\$VoxStart
NumVoxels=\$VoxStop  

if [ $Hemisphere = "L" ] ; then 
  hemisphere="l"
  HEMISPHERE="LEFT"
  hemispherew="left"
elif [ $Hemisphere = "R" ] ; then 
  hemisphere="r"
  hemispherew="right"
  HEMISPHERE="RIGHT"
fi

while [ \$i -le \$NumVoxels ] ; do
  lsoutput=\`ls "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Corrs/Voxel"\$i"__*.border\`
  File=\`expr match "\$lsoutput" '.*__\(.*\)\.border'\`
  X=\`echo "\$File" | cut -d "_" -f 1\`
  Y=\`echo "\$File" | cut -d "_" -f 2\`
  Z=\`echo "\$File" | cut -d "_" -f 3\`
  if [ \$i -le 9 ] ; then
    Zeroes="0000"
  elif [[ \$i -ge 10 && \$i -le 99 ]] ; then
    Zeroes="000"
  elif [[ \$i -ge 100 && \$i -le 999 ]] ; then
    Zeroes="00"
  elif [[ \$i -ge 1000 && \$i -le 9999 ]] ; then
    Zeroes="0"
  elif [ \$i -ge 10000 ] ; then
    Zeroes=""
  fi
  caret_command -surface-border-projection "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".midthickness.Fiducial.coord "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".sphere.73730.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Corrs/Voxel"\$i"__"\$X"_"\$Y"_"\$Z".border "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Corrs/Projs/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".borderproj
  caret_command -surface-border-to-metric "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".FLAT_CARTESIAN.73730.coord "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".CUT.73730.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Corrs/Projs/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".borderproj "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrMetrics/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric
  caret_command -metric-smoothing "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".FLAT_CARTESIAN.73730.coord "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".CUT.73730.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrMetrics/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrMetrics/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric DILATE 5 1
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
    chmod +x "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/"$Hemisphere"_k_equal_"$k".sh
    echo "Queing Voxels ""$VoxStart"" to ""$VoxStop"
    fsl_sub -q short.q "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder
    k=`echo "$k + 1" | bc`
  done
  FinishedVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics | wc -l`
  echo "Waiting for Metric Making Processes to finish"
  while [ $FinishedVoxels -lt $NumVoxels ] ; do
    sleep 2
    FinishedVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics | wc -l`
  done
  rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Corrs
  #rm "$Hemisphere"_k_equal_"$k".sh 
  echo "fcMRI Corr Metrics Complete"" in the ""$Hemisphere"" Hemisphere"
done

