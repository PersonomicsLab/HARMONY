STUDIES="HCD HCA STACT BANDA MDD"

for STUDY in $STUDIES 

do
  Project="CCF_${STUDY}_STG"
  StudyFolder="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/MMP1.0/${Project}"
  SUBJLISTS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/subject_lists"
  PROJDIR=/ceph/intradb/archive/CinaB/${Project}

  #Subjlist="NDARAC789HEZ_MR"

  if [[ "$STUDY" == "HCA" || "$STUDY" == "HCD" || "$STUDY" == "HCP_1200" ]]; then
          sessions=$(cat "$SUBJLISTS/${STUDY}Controls")
  fi

  if [[ "$STUDY" == "ANXPE" || "$STUDY" == "MDD" || "$STUDY" == "BANDA" || "$STUDY" == "STACT" ]]; then
      sessions=$(ls $PROJDIR)
  fi
  
  #sessions="HCD0012815_V1_MR"
  LowResMesh="32"
  RegName="MSMAll"  MyelinCorrection="_BC"
  CorticalLabel="/home/plenzini/Harmony/MMP1.0/brainmappers/lib/Q1-Q6_RelatedValidation210.CorticalAreas_dil_Final_Final_Areas_Group_Colors.32k_fs_LR.dlabel.nii"
  ParcelSTRING="_210V_MPM"

  Caret7_Command="wb_command"

  for sess in ${sessions} ; do
    cp -sR ${PROJDIR}/${sess} ${StudyFolder}/.
    ./run_HCP2016_subj.sh ${StudyFolder} ${sess} ${LowResMesh} ${RegName} ${MyelinCorrection} ${CorticalLabel} ${ParcelSTRING} ${Caret7_Command}
    echo "set -- ${StudyFolder} ${sess} ${LowResMesh} ${RegName} ${MyelinCorrection} ${CorticalLabel} ${ParcelSTRING} ${Caret7_Command}"
  done


done

