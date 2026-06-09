#!/bin/bash
set -x

#export PATH="$PATH:/usr/local/freesurfer/bin"

AtlasFolder="/media/1TB/caret/data_files/standard_mesh_atlases"
#CaretFolder="/media/1TB/Connectome_Project/ac_9_16_09/ForFreeSurferTest"
#dataFolder="/media/1TB/Connectome_Project/ac_9_16_09/data"
#CaretFolder="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/ForFreeSurferTest"

#AtlasFolder="/backup/donna/WUSTL/HCP/standard_mesh_atlases"
#CaretFolder="/backup/donna/WUSTL/HCP/ac_9_16_09/ForFreeSurfer"
#Subject="Minn_ac1"

SUBJECTS_DIR=/media/1TB/freesurfer/subjects

#CaretFolder="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/ForFreeSurferTest"
#Subject="Glasser_Pilot"

CaretFolder="/media/2TBB/Connectome_Project/mb_11_13_09/ForFreeSurfer"
Subject="Minn_mb1"

FreeSurferFolder="$SUBJECTS_DIR/$Subject"
T1Volume=$Subject #No .nii.gz
dataFolder="$CaretFolder/../data"

Species="Human"
T1MeasurementVolume="T1StructSkull.nii.gz"

if [ ! -e "$CaretFolder"/ROIs ] ; then
  mkdir "$CaretFolder"/ROIs
fi
if [ ! -e "$CaretFolder"/Results ] ; then
  mkdir "$CaretFolder"/Results
fi
if [ ! -e "$CaretFolder"/xfms ] ; then
  mkdir "$CaretFolder"/xfms
fi

MatrixX=`mri_info "$FreeSurferFolder"/mri/brain.finalsurfs.mgz | grep "c_r" | cut -d "=" -f 5 | sed s/" "/""/g`
MatrixY=`mri_info "$FreeSurferFolder"/mri/brain.finalsurfs.mgz | grep "c_a" | cut -d "=" -f 5 | sed s/" "/""/g`
MatrixZ=`mri_info "$FreeSurferFolder"/mri/brain.finalsurfs.mgz | grep "c_s" | cut -d "=" -f 5 | sed s/" "/""/g`
Matrix1=`echo "1 0 0 ""$MatrixX"`
Matrix2=`echo "0 1 0 ""$MatrixY"`
Matrix3=`echo "0 0 1 ""$MatrixZ"`
Matrix4=`echo "0 0 0 1"`
Matrix=`echo "$Matrix1"" ""$Matrix2"" ""$Matrix3"" ""$Matrix4"`
echo $Matrix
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
###########################################
  ##Replace downsampling step with registration step here (direct 150K freesurfer surface registration to PALS)  It is important that naming conventions used in this script are kept, as downstream scripts rely on them
###########################################
  caret_command -deformation-map-create SPHERE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere_6.73730.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map
###########################################
  for Surface in white midthickness pial ; do
    caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map COORDINATE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".raw.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord
    caret_command -file-convert -sc -is CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo -os CARET "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo FIDUCIAL CLOSED
    caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec FIDUCIALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord
  done
  caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map SURFACE_SHAPE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.surface_shape "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec surface_shape_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape
  caret_command -deformation-map-apply "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map METRIC_AVERAGE_TILE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".raw.metric "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.metric
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec metric_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Fiducial.metric
  caret_command -surface-generate-inflated "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo -iterations-scale 1 -generate-inflated -generate-very-inflated -generate-ellipsoid -output-spec "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec -output-inflated-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Inflated.coord -output-very-inflated-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Very.Inflated.coord -output-ellipsoid-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Ellipsoid.coord
  DIR=`pwd`
  cd $CaretFolder
  ###########################################
  # Fix structure tag in coord files
  ###########################################
  for COORD in *"$Hemisphere".*.coord ; do
    caret_command -file-convert -format-convert ASCII $COORD
    sed "s/structure .*/structure $hemispherew/g" $COORD > $COORD.rev
    mv $COORD.rev $COORD
  done
  ########################################################
  # Generating depth (needed for auto-landmarks)
  ########################################################
  caret_command -volume-create 176 208 176 "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii
  caret_command -volume-set-origin "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii -88.5 -123.5 -74.5
  caret_command -volume-set-spacing "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii 1.0 1.0 1.0
  caret_command -surface-to-segmentation-volume "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii
  caret_command -surface-identify-sulci "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec $HEMISPHERE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".segmentation.nii "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord NIFTI_GZIP
  ########################################################
  # Generating landmarks
  ########################################################
  cp $AtlasFolder/TEMPLATE.areacolor "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".areacolor
  cp $AtlasFolder/ForSPHERICAL.REGISTRATION_Human.Class3.bordercolor "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".bordercolor
  caret_command -surface-border-landmark-identification 711-2C-111 "$CaretFolder"/"$T1Volume".nii.gz "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Inflated.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Very.Inflated.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Ellipsoid.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Initial.73730.paint "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Initial.73730.paint 1 "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Initial.73730.surface_shape Depth "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".areacolor "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".areacolor "" "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".vocabulary "" "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks.borderproj "" "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".bordercolor
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec border_color_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".bordercolor
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec borderproj_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks.borderproj

  echo "Check and tweak the landmarks before running postborder script."
########################################################
  cd $DIR
done
