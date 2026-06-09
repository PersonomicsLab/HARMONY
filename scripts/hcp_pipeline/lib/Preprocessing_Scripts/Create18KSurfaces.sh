#!/bin/bash

Path="$1"
Path="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot" #
Subject="$2"
Subject="Glasser_Pilot" #
WORKINGDATAPATH="$Path/$Subject"
WORKINGDATAPATH="$Path" #
Species="Human"
AtlasFolder="/media/1TB/caret/data_files/standard_mesh_atlases"

if [ ! -e "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K ] ; then
  mkdir "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K
else
  rm -r "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K
  mkdir "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K
fi

if [ ! -e "$WORKINGDATAPATH"/ForFreeSurfer/PALS ] ; then
  mkdir "$WORKINGDATAPATH"/ForFreeSurfer/PALS
else
  rm -r "$WORKINGDATAPATH"/ForFreeSurfer/PALS
  mkdir "$WORKINGDATAPATH"/ForFreeSurfer/PALS
fi


for Hemisphere in L R ; do
  if [ $Hemisphere = "L" ] ; then
    hemispherew=left
  elif [ $Hemisphere = "R" ] ; then
    hemispherew=right
  fi
  cp "$AtlasFolder"/STANDARDsphere.5.03-11.18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo
  cp "$AtlasFolder"/SPHERE_EqualArea.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".sphere.reg.18434.coord
  caret_command -spec-file-create $Species $Subject $hemispherew OTHER -category Individual -spec-file-name "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec
  caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec volume_anatomy_file "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject".nii.gz
  caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec volume_anatomy_file "$WORKINGDATAPATH"/ForFreeSurfer/"$Subject"3.nii.gz
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".Sphere.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".sphere.reg.73730.coord #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.topo #
  caret_command -deformation-map-create SPHERE "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".sphere.reg.73730.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.topo "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".sphere.reg.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".PALS73K2PALS18K.deform_map
  caret_command -deformation-map-create SPHERE "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".sphere.reg.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".sphere.reg.73730.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.topo "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".PALS18K2PALS73K.deform_map
  caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec area_color_file "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".areacolor
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".white.73730.coord #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".midthickness.73730.coord #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".pial.Fiducial.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".pial.73730.coord #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".Sphere.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".sphere.reg.73730.coord #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".Inflated.73730.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".Inflated.73730.coord #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".Very.Inflated.73730.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".Very.Inflated.73730.coord #
  for Surface in white midthickness pial sphere.reg Inflated Very.Inflated ; do
    case "$Surface" in 
    "white")
    TYPE="FIDUCIALcoord_file"
    ;;
    "midthickness")
    TYPE="FIDUCIALcoord_file"
    ;;
    "pial")
    TYPE="FIDUCIALcoord_file"
    ;;
    "sphere.reg")
    TYPE="SPHERICALcoord_file"
    ;;
    "Inflated")
    TYPE="INFLATEDcoord_file"
    ;;
    "Very.Inflated")
    TYPE="VERY_INFLATEDcoord_file"
    ;;
    esac
    caret_command -deformation-map-apply "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".PALS73K2PALS18K.deform_map COORDINATE "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere"."$Surface".73730.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere"."$Surface".18434.coord
    caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec "$TYPE" "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere"."$Surface".18434.coord 
  done
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".Fiducial.surface_shape "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.surface_shape #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".Fiducial.metric "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.metric #
  cp "$WORKINGDATAPATH"/ForFreeSurfer/"$Species"."$Subject"."$Hemisphere".paint "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.paint #
  caret_command -deformation-map-apply "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".PALS73K2PALS18K.deform_map SURFACE_SHAPE "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.surface_shape "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.surface_shape
  caret_command -deformation-map-apply "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".PALS73K2PALS18K.deform_map METRIC_AVERAGE_TILE "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.metric "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.metric
  caret_command -deformation-map-apply "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".PALS73K2PALS18K.deform_map PAINT "$WORKINGDATAPATH"/ForFreeSurfer/PALS/"$Species"."$Subject"."$Hemisphere".73730.paint "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.paint
  caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec surface_shape_file "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.surface_shape
  caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec metric_file "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.metric
  caret_command -spec-file-add "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.spec paint_file "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.paint
  caret_command -file-convert -sc -is CARET "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".white.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo -os GS "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".white.18434.coord.gii
  caret_command -file-convert -sc -is CARET "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".18434.topo -os GS "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Species"."$Subject"."$Hemisphere".midthickness.18434.coord.gii
  caret_command -metric-file-create "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Hemisphere".Gifti.metric 1 -number-of-nodes 18434
  caret_command -file-convert -format-convert XML_BASE64 "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Hemisphere".Gifti.metric
  mv "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Hemisphere".Gifti.metric "$WORKINGDATAPATH"/ForFreeSurfer/PALS18K/"$Hemisphere".Gifti.gii
done



