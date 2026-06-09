CaretFolder="/media/1TB/Connectome_Project/b_9_23_09/ForFreeSurfer"
FreeSurferFolder="/usr/local/bin/freesurfer/subjects/Minn_b1"
AtlasFolder="/media/1TB/caret/data_files/standard_mesh_atlases"
#BedpostXDir="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/data.bedpostX"
dataFolder="/media/1TB/Connectome_Project/b_9_23_09/data"
Species="Human"
Subject="Minn_b1"
T1MeasurementVolume="T1StructSkull.nii.gz"
T1Volume="Minn_b1" #No .nii.gz
#xfmDIR="$CaretFolder"/xfms
#SeedSpaceFile="$CaretFolder"/"$Subject"3.nii.gz
#NumbFibers="3"
#xfmSurfaceSpace="standard"

if [ ! -e "$CaretFolder"/ROIs ] ; then
  mkdir "$CaretFolder"/ROIs
fi
if [ ! -e "$CaretFolder"/Results ] ; then
  mkdir "$CaretFolder"/Results
fi

if [ ! -e "$CaretFolder"/xfms ] ; then
  mkdir "$CaretFolder"/xfms
fi

#if [ ! -e "$CaretFolder"/xfms/"$xfmSurfaceSpace"2diff.mat ] ; then
  #cp "$dataFolder"/xfms/"$xfmSurfaceSpace"2diff.mat "$CaretFolder"/xfms/"$xfmSurfaceSpace"2diff.mat
#fi

#if [ ! -e "$CaretFolder"/xfms/diff2"$xfmSurfaceSpace".mat ] ; then
  #cp "$dataFolder"/xfms/diff2"$xfmSurfaceSpace".mat "$CaretFolder"/xfms/diff2"$xfmSurfaceSpace".mat
#fi

MatrixX=`mri_info "$FreeSurferFolder"/mri/brain.finalsurfs.mgz | grep "c_r" | cut -d "=" -f 5 | sed s/" "/""/g`
MatrixY=`mri_info "$FreeSurferFolder"/mri/brain.finalsurfs.mgz | grep "c_a" | cut -d "=" -f 5 | sed s/" "/""/g`
MatrixZ=`mri_info "$FreeSurferFolder"/mri/brain.finalsurfs.mgz | grep "c_s" | cut -d "=" -f 5 | sed s/" "/""/g`
Matrix1=`echo "1 0 0 ""$MatrixX"`
Matrix2=`echo "0 1 0 ""$MatrixY"`
Matrix3=`echo "0 0 1 ""$MatrixZ"`
Matrix4=`echo "0 0 0 1"`
Matrix=`echo "$Matrix1"" ""$Matrix2"" ""$Matrix3"" ""$Matrix4"`
flirt -in "$CaretFolder"/"$T1Volume" -ref "$CaretFolder"/"$T1Volume" -applyisoxfm 2 -out "$CaretFolder"/"$T1Volume"2
flirt -in "$CaretFolder"/"$T1Volume" -ref "$CaretFolder"/"$T1Volume" -applyisoxfm 3 -out "$CaretFolder"/"$T1Volume"3
fslmaths "$CaretFolder"/"$Subject".nii.gz "$CaretFolder"/"$Subject".nii.gz -odt float
mri_convert -rl "$CaretFolder"/"$Subject".nii.gz "$FreeSurferFolder"/mri/wmparc.mgz "$CaretFolder"/wmparc.nii.gz
mri_convert -rl "$CaretFolder"/"$Subject".nii.gz "$FreeSurferFolder"/mri/brain.finalsurfs.mgz "$CaretFolder"/brain.finalsurfs.nii.gz
fslmaths "$CaretFolder"/wmparc.nii.gz -bin "$CaretFolder"/wmparc_mask.nii.gz
for Hemisphere in L R ; do
  if [ $Hemisphere = "L" ] ; then 
    hemisphere="l"
    HEMISPHERE="LEFT"
    hemispherew="left"
  elif [ $Hemisphere = "R" ] ; then 
    hemisphere="r"
    hemispherew="right"
    HEMISPHERE="RIGHT"
  fi
  DIR=`pwd`
  cd $CaretFolder
    caret_command -spec-file-create $Species $Subject $hemispherew OTHER -category Individual -spec-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.spec
  cd $DIR
  for Surface in sphere white pial ; do
    caret_command -file-convert -sc -is FSS "$FreeSurferFolder"/surf/"$hemisphere"h."$Surface" -os CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.topo RAW CLOSED 
    caret_command -surface-apply-transformation-matrix "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord -matrix $Matrix
    caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.spec RAWcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord
  done
  caret_command -surface-average "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".pial.raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.raw.coord
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.spec RAWcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.raw.coord
  caret_command -file-convert -fsc2c "$FreeSurferFolder"/surf/"$hemisphere"h.sulc "$FreeSurferFolder"/surf/"$hemisphere"h.white "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.surface_shape
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.spec surface_shape_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.surface_shape
  caret_command -volume-map-to-surface "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.metric "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.metric METRIC_AVERAGE_NODES "$dataFolder"/"$T1MeasurementVolume"
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.spec metric_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.metric
  cd $CaretFolder
    caret_command -spec-file-create $Species $Subject $hemispherew OTHER -category Individual -spec-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec
  cd $DIR
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec volume_anatomy_file "$dataFolder"/"$T1MeasurementVolume"
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec volume_anatomy_file "$CaretFolder"/"$T1Volume".nii.gz
  cp "$AtlasFolder"/Human.PALS."$HEMISPHERE"/Human.sphere_6."$HEMISPHERE"_HEM.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo
  cp "$AtlasFolder"/Human.PALS."$HEMISPHERE"/Human.sphere_6.73730.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere_6.73730.coord
  caret_command -deformation-map-create SPHERE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere_6.73730.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map
  for Surface in white midthickness pial ; do
    caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map COORDINATE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord
    caret_command -file-convert -sc -is CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo -os CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo FIDUCIAL CLOSED
    caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec FIDUCIALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord
  done
  caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map SURFACE_SHAPE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.surface_shape "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec surface_shape_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape
  caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map METRIC_AVERAGE_TILE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.metric "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.metric
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec metric_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.metric
  caret_command -surface-generate-inflated "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo -iterations-scale 1 -generate-inflated -generate-very-inflated -generate-ellipsoid -generate-sphere -generate-cmw -output-spec "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec -output-inflated-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Inflated.coord -output-very-inflated-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Very.Inflated.coord -output-ellipsoid-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Elipsoid.coord -output-sphere-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Sphere.coord -output-cmw-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".CMW.coord
  caret_command -surface-curvature "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape -generate-mean-curvature
  caret_command -surface-region-of-interest-selection "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".WhiteMatterSurface.roi "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".WhiteMatterSurface.roi -all-nodes
  caret_command -paint-file-create "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint 1 -coordinate-file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord -set-column-name 1 "$Hemisphere"_FreeSurferWhiteMatterSurface_ROI.label
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec paint_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint
  caret_command -paint-assign-to-nodes "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint 1 "$Hemisphere"_FreeSurferWhiteMatterSurface_ROI.label -assign-from-roi-file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".WhiteMatterSurface.roi
  caret_command -file-convert -sc -is CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo -os FSS "$CaretFolder"/"$hemisphere"h.white.asc -outtext
  rm "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".WhiteMatterSurface.roi
  caret_command -color-file-create-missing-colors EXACT "" "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".areacolor "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec area_color_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".areacolor
  fslmaths "$CaretFolder"/"$T1Volume"3 -sub "$CaretFolder"/"$T1Volume"3 "$CaretFolder"/ROIs/"$Hemisphere"_FreeSurferWhiteMatterSurface3_ROI
  caret_command -surface-to-volume "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint 1 "$CaretFolder"/ROIs/"$Hemisphere"_FreeSurferWhiteMatterSurface3_ROI.nii.gz -inner 0 -outer 0 -step 0
  fslmaths "$CaretFolder"/"$T1Volume" -sub "$CaretFolder"/"$T1Volume" "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatter
  caret_command -surface-to-segmentation-volume "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatter.nii.gz
  fslmaths "$CaretFolder"/"$T1Volume"2 -sub "$CaretFolder"/"$T1Volume"2 "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatter2
  caret_command -surface-to-segmentation-volume "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatter2.nii.gz
  fslmaths "$CaretFolder"/"$T1Volume"3 -sub "$CaretFolder"/"$T1Volume"3 "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatter3
  caret_command -surface-to-segmentation-volume "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatter3.nii.gz
  #cp "$AtlasFolder"/STANDARDsphere.5.03-11.18434.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo
  #cp "$AtlasFolder"/SPHERE_EqualArea.18434.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".SPHERE_EqualArea.18434.coord
  #caret_command -spec-file-create $Species $Subject $hemispherew OTHER -category Individual -spec-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.spec
  #caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.spec volume_anatomy_file "$CaretFolder"/"$T1Volume".nii.gz
  #caret_command -deformation-map-create SPHERE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".SPHERE_EqualArea.18434.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Diffusion.deform_map
  #for Surface in white ; do
    #caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Diffusion.deform_map COORDINATE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Diffusion.coord
    #caret_command -file-convert -sc -is CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Diffusion.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo -os CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Diffusion.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo FIDUCIAL CLOSED
    #caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.spec FIDUCIALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Diffusion.coord
  #done
  #caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.spec CLOSEDtopo_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo
  #caret_command -surface-region-of-interest-selection "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Diffusion.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurferWhiteMatterSurface.roi "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurferWhiteMatterSurface.roi -all-nodes
  #caret_command -paint-file-create "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.paint 1 -coordinate-file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Diffusion.coord -set-column-name 1 "$Hemisphere"_FreeSurferWhiteMatterSurfaceD_ROI.label
  #caret_command -paint-assign-to-nodes "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.paint "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.paint 1 "$Hemisphere"_FreeSurferWhiteMatterSurfaceD_ROI.label -assign-from-roi-file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurferWhiteMatterSurface.roi -set-column-name "$Hemisphere"_FreeSurferWhiteMatterSurfaceD_ROI.label
  #caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.spec paint_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.paint
  #caret_command -color-file-create-missing-colors EXACT "" "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.areacolor "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.paint
  #caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.spec area_color_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.areacolor
  #rm "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurferWhiteMatterSurface.roi
  DIR=`pwd`
  cd "$CaretFolder"/ROIs
    #caret_command -file-convert -cp2fsl "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Diffusion.paint "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Diffusion.coord
    caret_command -file-convert -cp2fsl "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord    
  cd $DIR
  #caret_command -file-convert -sc -is CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Diffusion.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo -os FSS "$CaretFolder"/"$hemisphere"h.Diffusion.asc -outtext
  #fslmaths "$CaretFolder"/"$T1Volume" -sub "$CaretFolder"/"$T1Volume" "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatterSeed.nii.gz
  #caret_command -surface-to-segmentation-volume "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Diffusion.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".STANDARDsphere.5.03-11.18434.topo "$CaretFolder"/"$Hemisphere"_FreeSurferWhiteMatterSeed.nii.gz
done
fslmaths "$CaretFolder"/L_FreeSurferWhiteMatter -add "$CaretFolder"/R_FreeSurferWhiteMatter -bin "$CaretFolder"/FreeSurferWhiteMatter 
fslmaths "$CaretFolder"/L_FreeSurferWhiteMatter2 -add "$CaretFolder"/R_FreeSurferWhiteMatter2 -bin "$CaretFolder"/FreeSurferWhiteMatter2 
fslmaths "$CaretFolder"/L_FreeSurferWhiteMatter3 -add "$CaretFolder"/R_FreeSurferWhiteMatter3 -bin "$CaretFolder"/FreeSurferWhiteMatter3
#fslmaths "$CaretFolder"/L_FreeSurferWhiteMatterSeed.nii.gz -add "$CaretFolder"/R_FreeSurferWhiteMatterSeed.nii.gz -bin "$CaretFolder"/FreeSurferWhiteMatterSeed.nii.gz
#i=1
#while [ $i -le $NumbFibers ] ; do 
#  flirt -interp sinc -in "$BedpostXDir"/mean_f"$i"samples.nii.gz -ref "$SeedSpaceFile" -applyxfm -init "$xfmDIR"/diff2"$xfmSurfaceSpace".mat -out "$CaretFolder"/mean_f"$i"samples_str3_sinc.nii.gz
#  i=`echo "$i + 1" | bc`
#done

