#!/bin/sh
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

CaretFolder="/media/1TB/Connectome_Project/b_9_23_09/ForFreeSurferTest"
Subject="Minn_b1"

FreeSurferFolder="$SUBJECTS_DIR/$Subject"
T1Volume=$Subject #No .nii.gz
dataFolder="$CaretFolder/../data"

Species="Human"
T1MeasurementVolume="T1StructSkull.nii.gz"

BorderFinalString="dld"

BordersDelete="ATLAS_LANDMARK.CalcarineSulcus ATLAS_LANDMARK.CentralSulcus ATLAS_LANDMARK.MedWall.DORSAL ATLAS_LANDMARK.MedWall.VENTRAL ATLAS_LANDMARK.SF_STSant ATLAS_LANDMARK.SylvianFissure"

DownsampledFileSuffices="CMW.coord Ellipsoid.coord Fiducial.metric Fiducial.surface_shape Inflated.coord Landmarks.borderproj Landmarks.dld.borderproj Landmarks.dld.borderproj.bak midthickness.Fiducial.coord midthickness.Fiducial.mws.coord mws.roi paint pial.Fiducial.coord spec Sphere.coord Very.Inflated.coord vocabulary white.Fiducial.coord"

DownsampledFileSufficesII="sphere.mws.aligned.73730.coord sphere.mws.aligned.73730.deform_field"

cat > /tmp/rename_cleanspec.$$.sed <<EOF
s/deformed_//g
s/Fiducial.73730.metric/Fiducial.metric/g
s/Fiducial.73730.surface_shape/Fiducial.surface_shape/g
s/midthickness.Fiducial.mws.73730.coord/midthickness.Fiducial.coord/g
s/sphere.mws.aligned.73730.coord/Sphere.coord/g
s/73730.spec/spec/g
/Human.sphere_6_forFIDUCIAL.73730.coord/d
/Human.sphere_6.73730.coord/d
/Human_PALS_B12.LR.MEN_WOMEN.AVG-LANDMARKS_Core6.borderproj/d
/TEMPLATE_REG-with-POP-AVG_4K_NoFid.deform_map/d
/area_color_file /d
/border_color_file /d
/volume.*CerebralHull/d
EOF

cd $CaretFolder
mkdir FreeSurferMesh
mkdir Downsampled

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

  cp "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj.bak
  caret_command -surface-border-delete "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj $BordersDelete
  sed 's/MedialWall/MedWall/g' "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj > "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj.rev
  mv "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj.rev "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj

  rm -rf medial_wall_merged.borderproj
  caret_command -surface-border-merge "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj medial_wall_merged.borderproj MEDIAL.WALL LANDMARK.MedWall.VENTRAL LANDMARK.MedWall.DORSAL -close-border
  caret_command -surface-border-resample "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo medial_wall_merged.borderproj medial_wall_merged.borderproj 2.0 -border-name MEDIAL.WALL
  caret_command -surface-border-delete medial_wall_merged.borderproj medial_wall_merged.borderproj LANDMARK.MedWall.VENTRAL LANDMARK.MedWall.DORSAL

  caret_command -surface-region-of-interest-selection "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".mws.roi "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".mws.roi -border-projection medial_wall_merged.borderproj MEDIAL.WALL M 3D 0 NORMAL

  caret_command -surface-smoothing "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.mws.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo 1 500 0 -roi-file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".mws.roi 

  rm -rf medial_wall_merged.borderproj

  caret_command -surface-generate-inflated "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.mws.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo -generate-inflated -generate-very-inflated -generate-ellipsoid -generate-sphere  -generate-cmw -output-spec "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec -output-inflated-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Inflated.coord -output-very-inflated-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Very.Inflated.coord -output-ellipsoid-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Ellipsoid.coord -output-sphere-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.mws.73730.coord -output-cmw-file-name "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".CMW.coord

  caret_command -surface-sphere-multi-morph "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.mws.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.mws.73730.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo

  caret_command -surface-align-to-standard-orientation "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.mws.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".SPHERE_CYCLE4.73730.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.mws.aligned.73730.coord "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj LANDMARK.CentralSulcus

  ######################################################
  # Registration needs spec to have only one borderproj; 
  # fiducial; and spherical coord.  We'll remove others
  # for registration; then put back.
  # We can live without intermediate spheres altogether.
  ######################################################

  grep FIDUCIALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec > /tmp/"$Species"."$Subject"."$Hemisphere".spec.save

  sed '
/FIDUCIALcoord_file/d
/SPHERICALcoord_file/d
/borderproj_file/d
/topo_file/d
' "$Species"."$Subject"."$Hemisphere".spec > "$Species"."$Subject"."$Hemisphere".spec.rev
  mv "$Species"."$Subject"."$Hemisphere".spec.rev "$Species"."$Subject"."$Hemisphere".spec

  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec CLOSEDtopo_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec FIDUCIALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".midthickness.Fiducial.mws.coord
  caret_command -spec-file-add  "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec SPHERICALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.mws.aligned.73730.coord
  caret_command -spec-file-add  "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec borderproj_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".Landmarks."$BorderFinalString".borderproj

  caret_command -surface-register-sphere-spec-only \
N \
$AtlasFolder/TEMPLATE_REG-with-POP-AVG_4K_NoFid.deform_map \
"$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec \
$AtlasFolder/Human.PALS_B12.LR.REGISTER-with-INDIVIDUAL.73730.spec

  for Surface in white pial ; do
    caret_command -deformation-map-apply $AtlasFolder/deformed_"$Species"."$Subject"."$Hemisphere".73730.deform_map COORDINATE "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord $AtlasFolder/deformed_"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord
  done

  ######################################################
  # Clean up, move, rename files after registration
  ######################################################
  mv $CaretFolder/spherical_morph_distortion.surface_shape $CaretFolder/Downsampled/"$Species"."$Subject"."$Hemisphere".spherical_morph_distortion.surface_shape
  mv "$Species"."$Subject"."$Hemisphere".*.raw.* FreeSurferMesh
  mv "$Species"."$Subject"."$Hemisphere".raw.* FreeSurferMesh
  mv "$Species"."$Subject"."$Hemisphere".FreeSurfer2Caret.deform_map FreeSurferMesh
  mv "$Species"."$Subject"."$Hemisphere".*73730* Downsampled
  mv "$Species"."$Subject"."$Hemisphere".*.nii* Downsampled
  mv "$Species"."$Subject"."$Hemisphere".*.vtk Downsampled
  mv deformed__sphere_cycle_*.coord Downsampled
  for Suffix in `echo $DownsampledFileSuffices`
  do
    mv "$Species"."$Subject"."$Hemisphere".$Suffix Downsampled
  done
  for Suffix in `echo $DownsampledFileSufficesII`
  do
    mv deformed_"$Species"."$Subject"."$Hemisphere".$Suffix Downsampled
  done
  for File in `ls $AtlasFolder/deformed_"$Species"."$Subject"."$Hemisphere".*`
  do
    NewFile=`basename $File | sed -f /tmp/rename_cleanspec.$$.sed`
    mv $File $NewFile
  done
  cp "$AtlasFolder"/Human.PALS."$HEMISPHERE"/Human.sphere_6."$HEMISPHERE"_HEM.73730.topo "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".sphere.73730.topo
  sed "s/Human.sphere_6.73730.topo/$Species.$Subject.$Hemisphere.sphere.73730.topo/g" "$Species"."$Subject"."$Hemisphere".spec | sed -f /tmp/rename_cleanspec.$$.sed > "$Species"."$Subject"."$Hemisphere".spec.rev
  mv "$Species"."$Subject"."$Hemisphere".spec.rev "$Species"."$Subject"."$Hemisphere".spec
  caret_command -spec-file-add  "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec area_color_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".areacolor
  caret_command -spec-file-add  "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec border_color_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".bordercolor
  cat /tmp/"$Species"."$Subject"."$Hemisphere".spec.save >> "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec

  ###########################################
  # Fix structure tag in coord files
  ###########################################
  for COORD in *"$Hemisphere".*.coord
  do
    caret_command -file-convert -format-convert ASCII $COORD
    sed "s/structure .*/structure $hemispherew/g" $COORD > $COORD.rev
    mv $COORD.rev $COORD
  done
  ####################################
  # End postborder; begin Matt's steps
  ####################################
  # inflated, very inflated, etc. generated before registration
  cp "$AtlasFolder"/Human.PALS_B12.$HEMISPHERE.FLAT.CartSTD.73730.coord $CaretFolder/"$Species"."$Subject"."$Hemisphere".FLAT_CARTESIAN.73730.coord
  cp "$AtlasFolder"/Human.PALS_B12.$HEMISPHERE.CUTS.CartSTD.73730.topo $CaretFolder/"$Species"."$Subject"."$Hemisphere".CUT.73730.topo
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec FLATcoord_file $CaretFolder/"$Species"."$Subject"."$Hemisphere".FLAT_CARTESIAN.73730.coord
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec CUTtopo_file $CaretFolder/"$Species"."$Subject"."$Hemisphere".CUT.73730.topo
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec volume_anatomy_file "$CaretFolder"/"$T1Volume".nii.gz
  caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec volume_anatomy_file "$CaretFolder"/"$T1Volume"3.nii.gz

  for Surface in white pial ; do
    caret_command -spec-file-add "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".spec FIDUCIALcoord_file "$CaretFolder"/"$Species"."$Subject"."$Hemisphere"."$Surface".Fiducial.coord
  done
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
  cd "$CaretFolder"/ROIs
    caret_command -file-convert -cp2fsl "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".paint "$CaretFolder"/"$Species"."$Subject"."$Hemisphere".white.Fiducial.coord    
  cd $CaretFolder
done

fslmaths "$CaretFolder"/L_FreeSurferWhiteMatter -add "$CaretFolder"/R_FreeSurferWhiteMatter -bin "$CaretFolder"/FreeSurferWhiteMatter 
fslmaths "$CaretFolder"/L_FreeSurferWhiteMatter2 -add "$CaretFolder"/R_FreeSurferWhiteMatter2 -bin "$CaretFolder"/FreeSurferWhiteMatter2 
fslmaths "$CaretFolder"/L_FreeSurferWhiteMatter3 -add "$CaretFolder"/R_FreeSurferWhiteMatter3 -bin "$CaretFolder"/FreeSurferWhiteMatter3
