#!/bin/bash

Path="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot"
#ResultFolder="_fcMRI_Results_Day1_New"
ResultFolder="fcMRI_Results_Day1_New"
fcMRIName="Day1_fcMRI_Preprocessed_Timecourse"
fcMRISeedMask="Midthickness"
Species="Human"
Subject="Glasser_Pilot"
ReRunFc="n" #is "y" or "n"
NumCores="16" #Change to the number of caret_command shell script processes you want to run at a time.

if [ ! -z $1 ] ; then
  HemisphereSTRING=$1
else
  HemisphereSTRING="L"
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
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results ] ; then
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results
  fi  
done

echo "Mapping fcMRI TimeCourse to Nodes"
for Hemisphere in $HemisphereSTRING ; do
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses ] ; then
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses
  else
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses
  fi  
  fslsplit "$Path"/FromAlex/"$fcMRIName"_3.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol -t
  i=0
  while [ $i -lt `ls "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol*.nii.gz | wc -l` ] ; do
    if [ $i -le 9 ] ; then
      Zeroes="000"
    elif [[ $i -ge 10 && $i -le 99 ]] ; then
      Zeroes="00"
    elif [[ $i -ge 100 && $i -le 999 ]] ; then
      Zeroes="0"
    elif [ $i -ge 1000 ] ; then
      Zeroes=""
    fi
    caret_command -volume-map-to-surface "$Path"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$Path"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol"$Zeroes""$i".metric "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol"$Zeroes""$i".metric METRIC_INTERPOLATED_VOXEL "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol"$Zeroes""$i".nii.gz
    caret_command -file-convert -format-convert XML_BASE64_GZIP "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol"$Zeroes""$i".metric
    mv "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol"$Zeroes""$i".metric "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/TimeCourses/Vol"$Zeroes""$i".gii
    i=`echo "$i + 1" | bc`
  done
done
echo "Mapping Complete"

for Hemisphere in $HemisphereSTRING ; do
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Voxels ] ; then
    if [ $ReRunFc = "y" ] ; then
      rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Voxels
      mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Voxels
    else
      echo "" > /dev/null
    fi
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Voxels    
  fi
done

echo "Doing Functional connectivity"
matlab <<M_PROG
functional_connectivity_seednodes('${Path}','${HemisphereSTRING}','${Subject}','${fcMRIName}','${ResultFolder}'); 
M_PROG
echo "Functional Connectivity Done"

for Hemisphere in $HemisphereSTRING ; do
  NumVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Voxels | wc -l`
  echo "Smoothing ""$NumVoxels"" Voxels in the ""$Hemisphere"" Hemisphere"
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Metrics ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Metrics
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Metrics
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Metrics    
  fi
  #NumCores="16"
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
  caret_command -volume-map-to-surface "\$Path"/ForFreeSurfer/PALS18K/"\$Species"."\$Subject"."\$Hemisphere".midthickness.18434.coord "\$Path"/ForFreeSurfer/PALS18K/"\$Species"."\$Subject"."\$Hemisphere".18434.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/Metrics/"\$Zeroes""\$i"_18434.metric "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/Metrics/"\$Zeroes""\$i"_18434.metric METRIC_INTERPOLATED_VOXEL "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/Voxels/"\$Zeroes""\$i"_18434.nii.gz
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
    chmod +x ./"$Hemisphere"_k_equal_"$k".sh
    #echo "Queing Voxels ""$VoxStart"" to ""$VoxStop"
    #fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder
    echo "Starting Voxels ""$VoxStart"" to ""$VoxStop"
    ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder &
    k=`echo "$k + 1" | bc`
  done
  wait
  echo "fcMRI Metrics Complete"" in the ""$Hemisphere"" Hemisphere"
done

for Hemisphere in $HemisphereSTRING ; do
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/CorrMetrics ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/CorrMetrics
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/CorrMetrics
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/CorrMetrics    
  fi
done

echo "Correlating Functional Connectivity"
matlab <<M_PROG
correlate_fcMRI_node_matrix('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Correlation Finished"

for Hemisphere in $HemisphereSTRING ; do
  NumNodes=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/CorrMetrics | wc -l`
  echo "Making Gradient Metrics of ""$NumNodes"" Nodes in the ""$Hemisphere"" Hemisphere"
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics    
  fi
  if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradVectors ] ; then
    rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradVectors
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradVectors
  else
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradVectors    
  fi

  #NumCores="16"
  k=1
  Step=`echo "$NumNodes / $NumCores" | bc`
  Remainder=`echo "$NumNodes % $NumCores" | bc`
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
  caret_command -metric-gradient "\$Path"/ForFreeSurfer/PALS18K/"\$Species"."\$Subject"."\$Hemisphere".midthickness.18434.coord "\$Path"/ForFreeSurfer/PALS18K/"\$Species"."\$Subject"."\$Hemisphere".18434.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/CorrMetrics/"\$Zeroes""\$i"_18434.metric 1 "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/GradVectors/"\$Zeroes""\$i"_18434.vector.gii "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/GradMetrics/"\$Zeroes""\$i"_18434.metric 1 1 true
  caret_command -metric-set-column-name "\$Path"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/GradMetrics/"\$Zeroes""\$i"_18434.metric 1 "\$Zeroes""\$i"
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
    chmod +x ./"$Hemisphere"_k_equal_"$k".sh
    #echo "Queing Nodes ""$VoxStart"" to ""$VoxStop"
    #fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder
    echo "Starting Nodes ""$VoxStart"" to ""$VoxStop"
    ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder &
    k=`echo "$k + 1" | bc`
    #rm "$Hemisphere"_k_equal_"$k".sh 
  done
  #FinishedNodes=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics | wc -l`
  #while [ $FinishedNodes -lt $NumNodes ] ; do
    #sleep 5
    #FinishedNodes=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics | wc -l`
  #done
  wait
  echo "Gradient Metrics Complete in the ""$Hemisphere"" Hemisphere"
  echo "Averageing Gradient Metrics"
  Files=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics"$pd" | sed s/".metric"/".metric 1"/g`
  DIR=`pwd`
  cd "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradMetrics
  caret_command -metric-composite-identified-columns "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/AllGrads.metric $Files
  cd $DIR
  caret_command -metric-math "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/AllGrads.metric "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/AllGradsAvg.metric fcMRIGradsAvg nodeavg
  caret_command -metric-composite-identified-columns "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/AllGradsAvg.metric "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/AllGradsAvg.metric fcMRIGradsAvg
  echo "Gradient Average Complete"
  echo "Calculating Local Extrema"
  j=1
  while [ $j -le 10 ] ; do
    caret_command -metric-file-create "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/LocalExtrema_Depth"$j".metric 1 -number-of-nodes 18434
    caret_command -metric-extrema "$Path"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$Path"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/AllGradsAvg.metric 1 "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/LocalExtrema_Depth"$j".metric 1 "$j"
    caret_command -metric-smoothing "$Path"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$Path"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/LocalExtrema_Depth"$j".metric "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/LocalExtrema_Depth"$j"_Dil.metric DILATE 1 1
    j=`echo "$j + 1" | bc`
  done
  echo "Local Extrema Complete"
  echo "Removing Vector Files"
  rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/GradVectors
  echo "Vector Files Removed"
done

