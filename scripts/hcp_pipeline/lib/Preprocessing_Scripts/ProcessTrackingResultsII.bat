Path="/media/1TB/Connectome_Project/ac_9_16_09"
ResultFolder="_FreeSurferWhiteMatter_Results_volume_pd3f"
ROIDir="_FreeSurferWhiteMatter_Results_volume_both"
Species="Human"
Subject="Minn_ac1"
#NumbFibers="3"
NumbParts="12"
if [ ! -z $1 ] ; then
  HemisphereSTRING=$1
else
  HemisphereSTRING="L R"
fi
echo "Analyzing ""$HemisphereSTRING"

for Hemisphere in $HemisphereSTRING ; do
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/1/coords_for_fdt_matrix2.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/coords_for_fdt_matrix2.nii.gz
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/1/tract_space_coords_for_fdt_matrix2.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/tract_space_coords_for_fdt_matrix2.nii.gz
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/1/lookup_tractspace_fdt_matrix2.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/lookup_tractspace_fdt_matrix2.nii.gz
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/1/fdt_matrix2.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_matrix2.nii.gz
  cp "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/1/fdt_paths.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_paths.nii.gz
done

#if [ ! -e "$Path"/ForFreeSurfer/mean_f1samples_str3_sinc.nii.gz ] ; then
  #echo "Moving Fiber Weights to Seed Space"
  #i=1
  #while [ $i -le $NumbFibers ] ; do 
    #flirt -interp sinc -in "$Path"/data.bedpostX/mean_f"$i"samples.nii.gz -ref "$Path"/ForFreeSurfer/"$Subject"3 -applyxfm -init "$Path"/ForFreeSurfer/xfms/diff2standard.mat -out "$Path"/ForFreeSurfer/mean_f"$i"samples_str3_sinc.nii.gz
    #i=`echo "$i + 1" | bc`
  #done
  #echo "Fiber Weights in Seed Space"
#fi

#echo "Weighting Fibers"
#matlab <<M_PROG
#fourfiberweight_fdtmatrix_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}',${NumbFibers});
#M_PROG
#echo "Fiber Weighting Done"

echo "Combining Matricies"
for Hemisphere in $HemisphereSTRING ; do
  i=2
  while [ $i -le $NumbParts ] ; do
    fslmaths "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_matrix2.nii.gz -add "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/"$i"/fdt_matrix2.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_matrix2.nii.gz
    fslmaths "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_paths.nii.gz -add "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/"$i"/fdt_paths.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_paths.nii.gz
    i=`echo "$i + 1" | bc`
  done
    mv "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_matrix2.nii.gz "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/fdt_matrix2_direct.nii.gz
done
echo "Matrix Combined"

echo "Building Coords File"
matlab <<M_PROG
build_coords_file('${Path}','${HemisphereSTRING}','${ROIDir}','${ResultFolder}');
M_PROG
echo "Building Coords File Done"

for Hemisphere in $HemisphereSTRING ; do
  if [ ! -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/orig ] ; then
    mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/orig
  fi
done

echo "Finding Indirect Connections"
matlab <<M_PROG
indirect_connector_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}')
M_PROG
echo "Indirect Connections Complete"


echo "Transposing Volume Connectivity Matrix to Surface Distributions"
matlab <<M_PROG
surface_select_transpose_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Transposing Done"

echo "Removing Rows with Zeroes"
matlab <<M_PROG
emptyfdt_remover_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Rows with Zeros Removed"

echo "Splitting Matrix for Smoothing"
for Hemisphere in $HemisphereSTRING ; do
  for di in direct indirect ; do
    for Matrix in f i ; do
      if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2"$Matrix"_"$di" ] ; then
        rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2"$Matrix"_"$di"
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2"$Matrix"_"$di"
      else
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2"$Matrix"_"$di"    
      fi
    done
  done
done
matlab <<M_PROG
Voxel_fdt_maker2_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Splitting Done"



for Hemisphere in $HemisphereSTRING ; do
  for di in direct indirect ; do
    for Matrix in f i ; do
      NumVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Voxels2"$Matrix"_"$di" | wc -l`
      echo "Smoothing ""$NumVoxels"" Voxels in the ""$Hemisphere"" Hemisphere"
      if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/SmoothedVoxels2"$Matrix"_"$di" ] ; then
        rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/SmoothedVoxels2"$Matrix"_"$di"
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/SmoothedVoxels2"$Matrix"_"$di"
      else
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/SmoothedVoxels2"$Matrix"_"$di"    
      fi
      if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics"$Matrix"_"$di" ] ; then
        rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics"$Matrix"_"$di"
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics"$Matrix"_"$di"
      else
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/Metrics"$Matrix"_"$di"    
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
Matrix=\$8
di=\$9
i=\$VoxStart
NumVoxels=\$VoxStop
while [ \$i -le \$NumVoxels ] ; do
  lsoutput=\`ls "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Voxels2"\$Matrix"_"\$di"/Voxel"\$i"__*.nii.gz\`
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
  fslmaths "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Voxels2"\$Matrix"_"\$di"/Voxel"\$i"__"\$X"_"\$Y"_"\$Z".nii.gz -s 2.55 "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/SmoothedVoxels2"\$Matrix"_"\$di"/Voxel"\$i"__"\$X"_"\$Y"_"\$Z".nii.gz&&caret_command -volume-map-to-surface "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".white.Fiducial.coord "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".sphere.73730.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Metrics"\$Matrix"_"\$di"/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/Metrics"\$Matrix"_"\$di"/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric METRIC_AVERAGE_NODES "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/SmoothedVoxels2"\$Matrix"_"\$di"/Voxel"\$i"__"\$X"_"\$Y"_"\$Z".nii.gz
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
        chmod +x ./"$Hemisphere"_k_equal_"$k".sh
        echo "Queing Voxels ""$VoxStart"" to ""$VoxStop"
        fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder $Matrix $di
        k=`echo "$k + 1" | bc`
      done
      FinishedVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/SmoothedVoxels2"$Matrix"_"$di" | wc -l`
      echo "Waiting for Smoothing Processes to finish"
      while [ $FinishedVoxels -lt $NumVoxels ] ; do
        sleep 2
        FinishedVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/SmoothedVoxels2"$Matrix"_"$di" | wc -l`
      done
      echo "Smoothing Complete in the ""$Hemisphere"" Hemisphere"
    done
  done
done


echo "Recombining Smoothed Path Distributions"
matlab <<M_PROG
recombine_fdt_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Matrix Recombined"


echo "Correlating Path Distributions"
matlab <<M_PROG
correlate_fdtmatrix_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Correlation Finished"

echo "Splitting Matrix for Correlation Metrics"
for Hemisphere in $HemisphereSTRING ; do
  for di in direct indirect ; do
    for Matrix in f i "fi" ; do
      if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrVoxels"$Matrix"_"$di" ] ; then
        rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrVoxels"$Matrix"_"$di"
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrVoxels"$Matrix"_"$di"
      else
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrVoxels"$Matrix"_"$di"    
      fi
    done
  done
done
matlab <<M_PROG
Voxel_Corr2_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Splitting Done"



for Hemisphere in $HemisphereSTRING ; do
  for di in direct indirect ; do
    for Matrix in f i ; do
      NumVoxels=`ls "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrVoxels"$Matrix"_"$di" | wc -l`
      echo "Making Correlation Metrics of ""$NumVoxels"" Voxels in the ""$Hemisphere"" Hemisphere"
      if [ -e "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics"$Matrix"_"$di" ] ; then
        rm -r "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics"$Matrix"_"$di"
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics"$Matrix"_"$di"
      else
        mkdir "$Path"/ForFreeSurfer/Results/"$Hemisphere""$ResultFolder"/CorrMetrics"$Matrix"_"$di"    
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
Matrix=\$8
di=\$9
i=\$VoxStart
NumVoxels=\$VoxStop
while [ \$i -le \$NumVoxels ] ; do
  lsoutput=\`ls "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrVoxels"\$Matrix"_"\$di"/Voxel"\$i"__*.nii.gz\`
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
  caret_command -volume-map-to-surface "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".white.Fiducial.coord "\$Path"/ForFreeSurfer/"\$Species"."\$Subject"."\$Hemisphere".sphere.73730.topo "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrMetrics"\$Matrix"_"\$di"/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrMetrics"\$Matrix"_"\$di"/"\$Zeroes""\$i"_Voxel_"\$X"_"\$Y"_"\$Z".metric METRIC_AVERAGE_NODES "\$Path"/ForFreeSurfer/Results/"\$Hemisphere""\$ResultFolder"/CorrVoxels"\$Matrix"_"\$di"/Voxel"\$i"__"\$X"_"\$Y"_"\$Z".nii.gz
  echo \$i
  i=\`echo "\$i + 1" | bc\`
done
EOM
        chmod +x ./"$Hemisphere"_k_equal_"$k".sh
        echo "Queing Voxels ""$VoxStart"" to ""$VoxStop"
        fsl_sub -q short.q ./"$Hemisphere"_k_equal_"$k".sh $Path $Species $Subject $Hemisphere $VoxStart $VoxStop $ResultFolder $Matrix $di
        k=`echo "$k + 1" | bc`
      done
      #rm "$Hemisphere"_k_equal_"$k".sh 
      echo "Correlation Metrics Complete in the ""$Hemisphere"" Hemisphere"
    done
  done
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

  caret_command -surface-border-unprojection "$Path"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$Path"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo /media/1TB/Connectome_Project/CommonFiles/PALS_"$Hemisphere"_full_3mm.borderproj "$Path"/FromAlex/"$Hemisphere"_full_3mm_White.border

  #Begin Code from Alex's Script
  input="$Hemisphere"_full_3mm_White.border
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
  nodeatlas_maker_batch('${Path}','${Hemisphere}');
M_PROG
done
echo "Conversion Done"

echo "Converting Grid from XYZ to IJK"
matlab <<M_PROG
xyz2ijk_new_batch('${Path}','${Subject}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Grid Conversion Complete"

echo "Intersecting Grid with Matrix"
matlab <<M_PROG
coord_intersect_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Intersection Complete"

echo "Creating Grid-Based Matrix"
matlab <<M_PROG
ROIbased_fdtmatrix_new_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Matrix Complete"

echo "Combining Forward and Inverse Correlation Matricies"
matlab <<M_PROG
sum_rho_fDTI_iDTI_batch('${Path}','${HemisphereSTRING}','${ResultFolder}');
M_PROG
echo "Combination Complete"

#make CorrMetrics of fi_avg. Normalize and make path metrics?

for Gradinputs in "sfdt matrix2f_direct rho fDTI_direct" "sfdt matrix2fi_avg_direct rho fDTI_iDTI_avg_direct" "sfdt matrix2fi_avg_indirect rho fDTI_iDTI_avg_indirect" "sfdt matrix2f_indirect rho fDTI_indirect" "sfdt matrix2i_direct rho iDTI_direct" "sfdt matrix2i_indirect rho iDTI_indirect" ; do
  set -- $Gradinputs
  AlexPrefix=$1
  AlexMat=$2
  AlexdtiSuffix=$3
  GradientName=$4
  echo "Starting ""$GradientName"
  MakeGradients.sh $Path "$HemisphereSTRING" $ResultFolder Human $Subject white $AlexPrefix $AlexMat $AlexdtiSuffix $GradientName &
  NumbGrad=`pgrep MakeGradients.sh | wc -l`
  while [ $NumbGrad -ge 4 ] ; do
    sleep 10
    NumbGrad=`pgrep MakeGradients.sh | wc -l`
  done
done

