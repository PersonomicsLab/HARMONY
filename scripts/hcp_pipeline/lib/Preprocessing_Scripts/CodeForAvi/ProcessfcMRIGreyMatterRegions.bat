#!/bin/bash
Path="$1"
Subject="$2"
ResultFolder="$3"
fcMRIName="$4"
Species="Human"
ReRunFc="n" #is "y" or "n"
HemisphereSTRING="L R"
SmoothingFWHM="6" #in mm
SubcorticalSTRING="Accumbens_ROI.3 Amygdala_ROI.3 Caudate_ROI.3 Cerebellum_ROI.3 Hippocampus_ROI.3 Pallidum_ROI.3 Putamen_ROI.3 Thalamus_ROI.3 VentralDC_ROI.3"

WORKINGDATAPATH="$Path"/"$Subject"
Sigma=`echo "$SmoothingFWHM / ( 2 * ( sqrt ( 2 * l ( 2 ) ) ) )" | bc -l`
GradientHWHM=`echo "$SmoothingFWHM / 2" | bc`
echo "Analyzing ""$HemisphereSTRING"



for Hemisphere in $HemisphereSTRING ; do
  for Structure in Cortex $SubcorticalSTRING ; do
    if [ -e "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure" ] ; then
      if [ $ReRunFc = "y" ] ; then
        rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/Voxels
        mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/Voxels
        rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/L_Metrics
        mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/L_Metrics
        rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/R_Metrics
        mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/R_Metrics
        if [ $Structure = "Cortex" ] ; then
          rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrMetrics
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrMetrics
          rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/GradMetrics
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/GradMetrics
        else
          rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrVoxels
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrVoxels
          rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/GradVoxels
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/GradVoxels
        fi        
     fi
     else
        mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/Voxels
        mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/L_Metrics
        mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/R_Metrics
        if [ $Structure = "Cortex" ] ; then
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrMetrics
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/GradMetrics
        else
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrVoxels
          mkdir -p "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/GradVoxels
        fi        
    fi
  done
done

echo "Mapping fcMRI TimeCourse to Nodes and Smoothing Metrics at ""$SmoothingFWHM"" mm FWHM"
for Hemisphere in $HemisphereSTRING ; do
  function MapToSurface {
  if [ ! -e "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses ] ; then
    mkdir "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses
  else
    rm -r "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses
    mkdir "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses
  fi  
  fslsplit "$WORKINGDATAPATH"/data/"$fcMRIName".nii.gz "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/Vol -t
  i=0
  while [ $i -lt `ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/Vol*.nii.gz | wc -l` ] ; do
    if [ $i -le 9 ] ; then
      Zeroes="000"
    elif [[ $i -ge 10 && $i -le 99 ]] ; then
      Zeroes="00"
    elif [[ $i -ge 100 && $i -le 999 ]] ; then
      Zeroes="0"
    elif [ $i -ge 1000 ] ; then
      Zeroes=""
    fi
    caret_command -volume-map-to-surface "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/Vol"$Zeroes""$i".metric "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/Vol"$Zeroes""$i".metric METRIC_INTERPOLATED_VOXEL "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/Vol"$Zeroes""$i".nii.gz
    caret_command -metric-smoothing "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/Vol"$Zeroes""$i".metric "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/SurfaceTimeCourses/sVol"$Zeroes""$i".metric GEOGAUSS 1 1 -geo-gauss $Sigma 
    i=`echo "$i + 1" | bc`
  done
  }
  MapToSurface &
done
wait
echo "Mapping and Smoothing Complete"

echo "Smoothing Volume Timecourses Within Each ROI, Running Functional Connectivity, and Correlating Connectivity Patterns"
matlab <<M_PROG
functional_connectivity_all_greymatter('${WORKINGDATAPATH}','${HemisphereSTRING}','${Subject}','${fcMRIName}','${ResultFolder}','${SubcorticalSTRING}',${SmoothingFWHM}); 
M_PROG
echo "functional_connectivity_all_greymatter('${WORKINGDATAPATH}','${HemisphereSTRING}','${Subject}','${fcMRIName}','${ResultFolder}','${SubcorticalSTRING}',${SmoothingFWHM}); "
echo "Smoothing, Functional Connectivity and Correlations Done"


for Hemisphere in $HemisphereSTRING ; do
  NumNodes=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/CorrMetrics | wc -l`
  echo "Making Gradient Metrics of ""$NumNodes"" Nodes in the ""$Hemisphere"" Hemisphere"

  NumCores="16"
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

WORKINGDATAPATH=\$1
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
  caret_command -metric-gradient "\$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"\$Species"."\$Subject"."\$Hemisphere".midthickness.18434.coord "\$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"\$Species"."\$Subject"."\$Hemisphere".18434.topo "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/Cortex/CorrMetrics/"\$Zeroes""\$i"_18434.metric 1 NULL "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/Cortex/GradMetrics/"\$Zeroes""\$i"_18434.metric 1 true $GradientHWHM
  caret_command -metric-set-column-name "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/Cortex/GradMetrics/"\$Zeroes""\$i"_18434.metric 1 "\$Zeroes""\$i"
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
    chmod +x ./"$Hemisphere"_k_equal_"$k".sh
    echo "Queing Nodes ""$VoxStart"" to ""$VoxStop"
    fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $WORKINGDATAPATH $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder
    k=`echo "$k + 1" | bc`
    #rm "$Hemisphere"_k_equal_"$k".sh 
  done
  FinishedNodes=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/GradMetrics | wc -l`
  while [ $FinishedNodes -lt $NumNodes ] ; do
    sleep 5
    FinishedNodes=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/GradMetrics | wc -l`
  done
  echo "Gradient Metrics Complete in the ""$Hemisphere"" Hemisphere"
  echo "Averageing Gradient Metrics"
  Files=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/GradMetrics | sed s/".metric"/".metric 1"/g`
  DIR=`pwd`
  cd "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/GradMetrics
  caret_command -metric-composite-identified-columns "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/AllGrads.metric $Files
  cd $DIR
  caret_command -metric-math "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/AllGrads.metric "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/AllGradsAvg.metric "$Hemisphere"_fcMRIGradsAvg nodeavg
  caret_command -metric-composite-identified-columns "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/AllGradsAvg.metric "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/AllGradsAvg.metric "$Hemisphere"_fcMRIGradsAvg
  echo "Gradient Average Complete"
  echo "Calculating Local Extrema"
  j=1
  while [ $j -le 10 ] ; do
    caret_command -metric-file-create "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/LocalExtrema_Depth"$j".metric 1 -number-of-nodes 18434
    caret_command -metric-extrema "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/AllGradsAvg.metric 1 "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/LocalExtrema_Depth"$j".metric 1 "$j"
    caret_command -metric-smoothing "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/LocalExtrema_Depth"$j".metric "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/Cortex/LocalExtrema_Depth"$j"_Dil.metric DILATE 1 1
    j=`echo "$j + 1" | bc`
  done
  echo "Local Extrema Complete"
done

for Hemisphere in $HemisphereSTRING ; do
  for Structure in $SubcorticalSTRING ; do
    NumVox=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/CorrVoxels | wc -l`
    echo "Making Gradient Volumes of ""$NumVox"" Voxels in the ""$Structure"" of the ""$Hemisphere"" Hemisphere"
    NumCores="16"
    k=1
    Step=`echo "$NumVox / $NumCores" | bc`
    Remainder=`echo "$NumVox % $NumCores" | bc`
    MERGESTRING=""
    while [ $k -le $NumCores ] ; do
      VoxStart=`echo "(($k - 1) * $Step) + 1" | bc`
      VoxStop=`echo "$k * $Step" | bc`
      if [ $k -eq $NumCores ] ; then
        VoxStop=`echo "$VoxStop + $Remainder" | bc`
      fi
      cat <<EOM > ./"$Hemisphere"_k_equal_"$k".sh
#!/bin/bash

WORKINGDATAPATH=\$1
Species=\$2
Subject=\$3
Hemisphere=\$4
VoxStart=\$5
VoxStop=\$6
ResultFolder=\$7
Structure=\$8
k=\$9
VoxRun=\`echo "\$VoxStop - \$VoxStart + 1" | bc\`
echo \$VoxStart
echo \$VoxStop
echo \$VoxRun
Files=\`ls "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/CorrVoxels | head -\$VoxStop | tail -\$VoxRun\`
echo \$Files
MergeSTRING=""
for File in \$Files ; do
  FileStem=\`echo \$File | cut -d "." -f 1\`
  caret_command -volume-roi-gradient "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/CorrVoxels/"\$FileStem".nii.gz "\$WORKINGDATAPATH"/ForFreeSurfer/ROIs/"\$Hemisphere"_"\$Structure".nii.gz "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/GradVoxels/"\$FileStem".nii.gz $GradientHWHM
  echo \$File
  MergeSTRING=\`echo "\$MergeSTRING""\$WORKINGDATAPATH""/ForFreeSurfer/Results/""\$Hemisphere""_""\$ResultFolder""_Results/""\$Structure""/GradVoxels/""\$FileStem"" "\`
done
fslmerge -t "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/"\$k" \$MergeSTRING
fslmaths "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/"\$k" -Tmean "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/"\$k"Mean #This is nonoptimal for small numbers of voxels as there may be differences in the weight that each voxel contributes to the average
rm "\$WORKINGDATAPATH"/ForFreeSurfer/Results/"\$Hemisphere"_"\$ResultFolder"_Results/"\$Structure"/"\$k".nii.gz
EOM
      chmod +x ./"$Hemisphere"_k_equal_"$k".sh
      echo "Queing Voxels ""$VoxStart"" to ""$VoxStop"
      fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $WORKINGDATAPATH $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder $Structure $k
      MERGESTRING=`echo "$MERGESTRING""$WORKINGDATAPATH""/ForFreeSurfer/Results/""$Hemisphere""_""$ResultFolder""_Results/""$Structure""/""$k""Mean.nii.gz "`
      k=`echo "$k + 1" | bc`
      #rm "$Hemisphere"_k_equal_"$k".sh 
    done
    FinishedVox=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/*Mean.nii.gz | wc -l`
    while [ $FinishedVox -lt $NumCores ] ; do
      sleep 5
      FinishedVox=`ls "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/*Mean.nii.gz | wc -l`
    done
    echo "Gradient Volumes Complete in the ""$Hemisphere"" Hemisphere"
    fslmerge -t "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/AvgGrads $MERGESTRING
    fslmaths "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/AvgGrads -Tmean "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/AvgGrads
    rm $MERGESTRING
    echo "Calculating Local Extrema"
    caret_command -volume-roi-minima "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/AvgGrads.nii.gz "$WORKINGDATAPATH"/ForFreeSurfer/ROIs/"$Hemisphere"_"$Structure".nii.gz "$WORKINGDATAPATH"/ForFreeSurfer/Results/"$Hemisphere"_"$ResultFolder"_Results/"$Structure"/AvgGrads_Minima"$SmoothingFWHM".nii.gz $SmoothingFWHM
    echo "Local Extrema Complete"
  done
done

