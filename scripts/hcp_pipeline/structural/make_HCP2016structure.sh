todate=`date +%Y%m%d`
DATE=$todate
SCRIPTDIR=$PWD
TOOLS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/unharmonized/tools"
INROOT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/MMP1.0";
OUTDIR="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/idps/unharmonized/structural"
LIB="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/unharmonized/lib"

STUDIES="ANXPE HCA HCD BANDA MDD STACT"
STUDYALIAS="${STUDIES//CCF_/}"
STUDYALIAS="${STUDYALIAS//_STG/}"

#TYPE=$1
TYPES="Volumes Myelin Myelin_STD Surface_Areas Thicknesses Thicknesses_STD"
for TYPE in $TYPES
do


echo "****************"
echo "START"
echo ""

for STUDY in ${STUDIES} 
do
  StudyFolder=${INROOT}/CCF_${STUDY}_STG
  cut -d',' -f1 ${StudyFolder}/*${TYPE}.csv > ${StudyFolder}/subs
  sed -i 's/x___/src_subject_id/' ${StudyFolder}/subs
  sed -i 's/_MR//g' ${StudyFolder}/subs
  sed -i 's/_V1//g' ${StudyFolder}/subs
  sed -i 's/_V2//g' ${StudyFolder}/subs
  sed -i 's/_BL//g' ${StudyFolder}/subs
  sed -i 's/_01//g' ${StudyFolder}/subs
  sed -i 's/_02//g' ${StudyFolder}/subs
  sed -i 's/_03//g' ${StudyFolder}/subs
  sed -i 's/_04//g' ${StudyFolder}/subs
  sed -i 's/e/e_/g' ${StudyFolder}/subs
  sed -i 's/s/s_/g' ${StudyFolder}/subs
  sed -i 's/k/k_/g' ${StudyFolder}/subs
  sed -i 's/h/h_/g' ${StudyFolder}/subs

  paste -d',' ${StudyFolder}/subs ${StudyFolder}/*${TYPE}.csv > ${StudyFolder}/temp.csv 
  while IFS=, read -r line; do
    echo "$STUDY,$line"
  done < ${StudyFolder}/temp.csv | tail -n +2 > ${StudyFolder}/temp$STUDY
  rm -f ${StudyFolder}/temp.csv
done


cat ${INROOT}/CCF*/temp* > ${INROOT}/Harmony_Cortical_${TYPE}.csv

awk 'BEGIN{FS=OFS=","} {$3=$3"_MR"; print}' ${INROOT}/Harmony_Cortical_${TYPE}.csv > ${INROOT}/temp.csv && mv ${INROOT}/temp.csv ${INROOT}/Harmony_Cortical_${TYPE}.csv

rm -f ${INROOT}/CCF*/temp* 
  #tempCCF_ANXPE_STG tempCCF_MDD_STG 

cat ${LIB}/${TYPE}_header_asrow ${INROOT}/Harmony_Cortical_${TYPE}.csv | grep -v NaN > ${INROOT}/Harmony_hcpmmpv1_Cortical_${TYPE}_ImgFreeze${DATE}.csv

echo "Standardizing variable names and study strings..."
bash ${TOOLS}/standardize.sh ${INROOT}/Harmony_hcpmmpv1_Cortical_${TYPE}_ImgFreeze${DATE}.csv

if [ "$TYPE" = "Volumes" ]; then
    type="volume"
elif [ "$TYPE" = "Myelin" ]; then
    type="myelin"
elif [ "$TYPE" = "Myelin_STD" ]; then
    type="stdmyelin"
elif [ "$TYPE" = "Surface_Areas" ]; then
    type="area"
elif [ "$TYPE" = "Thicknesses" ]; then
    type="thickness"
elif [ "$TYPE" = "Thicknesses_STD" ]; then
    type="stdthickness"
else
    echo "Unknown TYPE: $TYPE"
    type=""
fi

echo "writing $OUTDIR/cortical_${type}_HCP2016_${DATE}.csv"
cp ${INROOT}/Harmony_hcpmmpv1_Cortical_${TYPE}_ImgFreeze${DATE}.csv $OUTDIR/cortical_${type}_HCP2016_${DATE}.csv
echo ""
echo "DONE"
echo ""

done

#rm ${StudyFolder}/Harmony_Cortical_${TYPE}.csv
