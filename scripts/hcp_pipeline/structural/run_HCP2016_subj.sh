#!/bin/bash

module load workbench

StudyFolder="${1}" 
Subject="${2}"

echo "***************"
echo "$Subject"
echo "***************"

LowResMesh="${3}"
RegName="${4}"
MyelinCorrection="${5}"
CorticalLabel="${6}"
ParcelSTRING="${7}"
Caret7_Command="${8}"

AtlasFolder="${StudyFolder}/${Subject}/MNINonLinear"
DownsampleFolder="${AtlasFolder}/fsaverage_LR${LowResMesh}k"
T1wFolder="${StudyFolder}/${Subject}/T1w"
T1wDownsampleFolder="${T1wFolder}/fsaverage_LR${LowResMesh}k"

if [ ${RegName} = "NONE" ] ; then
	RegSTRING=""
else
	RegSTRING="_${RegName}"
fi

#Cortical Thickness
${Caret7_Command} -cifti-parcellate ${DownsampleFolder}/${Subject}.thickness${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ${CorticalLabel} COLUMN ${DownsampleFolder}/${Subject}.thickness${RegSTRING}${ParcelSTRING}.${LowResMesh}k_fs_LR.pscalar.nii -cifti-weights ${T1wDownsampleFolder}/${Subject}.midthickness${RegSTRING}_va.${LowResMesh}k_fs_LR.dscalar.nii
${Caret7_Command} -cifti-parcellate ${DownsampleFolder}/${Subject}.thickness${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ${CorticalLabel} COLUMN ${DownsampleFolder}/${Subject}.thickness${RegSTRING}${ParcelSTRING}_std.${LowResMesh}k_fs_LR.pscalar.nii -cifti-weights ${T1wDownsampleFolder}/${Subject}.midthickness${RegSTRING}_va.${LowResMesh}k_fs_LR.dscalar.nii -method STDEV

if [ -e ${DownsampleFolder}/${Subject}.thickness${RegSTRING}${ParcelSTRING}${LowResMesh}k_fs_LR.pscalar.nii ] ; then 
  rm ${DownsampleFolder}/${Subject}.thickness${RegSTRING}${ParcelSTRING}${LowResMesh}k_fs_LR.pscalar.nii
fi

#Surface Volume
#Native mesh was ideal, but more trouble than worth (handling medial wall ROI in CIFTI became complex)

${Caret7_Command} -surface-wedge-volume ${T1wDownsampleFolder}/${Subject}.L.white${RegSTRING}.${LowResMesh}k_fs_LR.surf.gii ${T1wDownsampleFolder}/${Subject}.L.pial${RegSTRING}.${LowResMesh}k_fs_LR.surf.gii ${T1wDownsampleFolder}/L.surfvol.func.gii
${Caret7_Command} -surface-wedge-volume ${T1wDownsampleFolder}/${Subject}.R.white${RegSTRING}.${LowResMesh}k_fs_LR.surf.gii ${T1wDownsampleFolder}/${Subject}.R.pial${RegSTRING}.${LowResMesh}k_fs_LR.surf.gii ${T1wDownsampleFolder}/R.surfvol.func.gii

${Caret7_Command} -cifti-create-dense-from-template ${DownsampleFolder}/${Subject}.thickness${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ${DownsampleFolder}/${Subject}.CorticalVolume${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii -metric CORTEX_LEFT ${T1wDownsampleFolder}/L.surfvol.func.gii -metric CORTEX_RIGHT ${T1wDownsampleFolder}/R.surfvol.func.gii
rm ${T1wDownsampleFolder}/L.surfvol.func.gii ${T1wDownsampleFolder}/R.surfvol.func.gii 
${Caret7_Command} -cifti-parcellate ${DownsampleFolder}/${Subject}.CorticalVolume${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ${CorticalLabel} COLUMN ${DownsampleFolder}/${Subject}.CorticalVolume${RegSTRING}${ParcelSTRING}.${LowResMesh}k_fs_LR.pscalar.nii -method SUM 

#Surface Area
${Caret7_Command} -cifti-parcellate ${T1wDownsampleFolder}/${Subject}.midthickness${RegSTRING}_va.${LowResMesh}k_fs_LR.dscalar.nii ${CorticalLabel} COLUMN ${DownsampleFolder}/${Subject}.midthickness${RegSTRING}_va${ParcelSTRING}.${LowResMesh}k_fs_LR.pscalar.nii -method SUM 

#Transmit Corrected Myelin
echo "***"
echo "${DownsampleFolder}/${Subject}.MyelinMap${MyelinCorrection}${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii"

if [ -e ${DownsampleFolder}/${Subject}.MyelinMap${MyelinCorrection}${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ] ; then
  ${Caret7_Command} -cifti-parcellate ${DownsampleFolder}/${Subject}.MyelinMap${MyelinCorrection}${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ${CorticalLabel} COLUMN ${DownsampleFolder}/${Subject}.MyelinMap${MyelinCorrection}${RegSTRING}${ParcelSTRING}.${LowResMesh}k_fs_LR.pscalar.nii -cifti-weights ${T1wDownsampleFolder}/${Subject}.midthickness${RegSTRING}_va.${LowResMesh}k_fs_LR.dscalar.nii
  ${Caret7_Command} -cifti-parcellate ${DownsampleFolder}/${Subject}.MyelinMap${MyelinCorrection}${RegSTRING}.${LowResMesh}k_fs_LR.dscalar.nii ${CorticalLabel} COLUMN ${DownsampleFolder}/${Subject}.MyelinMap${MyelinCorrection}${RegSTRING}${ParcelSTRING}_std.${LowResMesh}k_fs_LR.pscalar.nii -cifti-weights ${T1wDownsampleFolder}/${Subject}.midthickness${RegSTRING}_va.${LowResMesh}k_fs_LR.dscalar.nii -method STDEV
fi

