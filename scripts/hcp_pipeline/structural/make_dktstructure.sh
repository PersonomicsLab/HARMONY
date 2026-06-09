todate=`date +%Y%m%d`
DATE=$todate
TOOLS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/unharmonized/tools"


INROOT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/DKT"
#HCP_1200 doesnt have DKT atlas.  Just DK so not grabbing"
STUDIES="ANXPE HCD HCA STACT BANDA MDD"
STUDYALIAS="${STUDIES//CCF_/}"
STUDYALIAS="${STUDYALIAS//_STG/}"
OUTFINALDIR="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/idps/unharmonized/structural"
#define this later when IDP is defined.
#OUTFINAL="cortical_${IDP}_DKT_${DATE}.csv"


echo "****************"
echo "START"

for i in $STUDIES
do
        echo $i
        bash ./run_dktstats2table.sh $i
done

MODEL="ANXPE"

echo ""
echo "Aggregating Aparc DKT stats..."
echo ""
echo "pwd = $PWD"
echo "changing working directory to"
pushd $INROOT

#concatenate all studies for a given hemi and idp
for IDP in area volume thickness
  do
  for HEMI in rh lh
   do
   #header from model will be the same for all studies but differetn for hemis and idps
   head -1 ${MODEL}/${HEMI}*${DATE}*${IDP}.simple.csv > DKTheader
   echo "study,$(cat DKTheader)" > newheader
   echo "Header $HEMI $IDP as this many fields:"
   tr , '\n' < newheader | wc

   #read all but header from each of the studies
   for STUDY in $STUDIES 
     do
     while IFS=, read -r line
       do
       echo "$STUDY,$line"
       done < $STUDY/${HEMI}*${DATE}*${IDP}.simple.csv | tail -n +2 > temp$STUDY
     done
     cat newheader temp* > Harmony_FreesurferDKTatlas_${HEMI}_${IDP}_ImgFreeze${DATE}.csv
     rm -f DKTheader newheader 
     rm -f temp*
   done
done

#NOW PUT LEFT AND RIGHT hemispheres into same file.  This will be different for volumes because of number of columns in aparc output
echo " "
echo "Note"
echo "Area and thickness have one extra column for total wm area and mean thickness, respectively"
echo "Also, BrainSegVolNotVent and eTIV are in last two columns of all rh and lh files"

for IDP in area thickness
do
  echo " "
  echo "pasting only first 35 columns from area and thickness left hemisphere"
  cut -d, -f1-35 Harmony_FreesurferDKTatlas_lh_${IDP}_ImgFreeze${DATE}.csv > templh
  cut -d, -f4- Harmony_FreesurferDKTatlas_rh_${IDP}_ImgFreeze${DATE}.csv > temprh
  paste -d, templh temprh > Harmony_FreesurferDKTatlas_${IDP}_ImgFreeze${DATE}.csv
  #check
  cut -d, -f2 Harmony_FreesurferDKTatlas_rh_${IDP}_ImgFreeze${DATE}.csv > test1
  cut -d, -f2 Harmony_FreesurferDKTatlas_lh_${IDP}_ImgFreeze${DATE}.csv > test2
  echo "any diffs between left and right files wrt subjects?"
  diff test1 test2

  #clean up 
  rm -f temprh templh test1 test2 
  echo "Standardizing variable names and study strings..."
  bash ${TOOLS}/standardize.sh Harmony_FreesurferDKTatlas_${IDP}_ImgFreeze${DATE}.csv
  echo "writing aggregated aparc DKT ${IDP} stats file to $OUTFINALDIR/cortical_${IDP}_DKT_${DATE}.csv" 
  cp Harmony_FreesurferDKTatlas_${IDP}_ImgFreeze${DATE}.csv $OUTFINALDIR/cortical_${IDP}_DKT_${DATE}.csv
done

#volume aparc output has one fewer columns
IDP=volume
  echo " "
  echo "pasting only first 34 columns from vol left hemisphere"
  cut -d, -f1-34 Harmony_FreesurferDKTatlas_lh_${IDP}_ImgFreeze${DATE}.csv > templh
  cut -d, -f4- Harmony_FreesurferDKTatlas_rh_${IDP}_ImgFreeze${DATE}.csv > temprh
  paste -d, templh temprh > Harmony_FreesurferDKTatlas_${IDP}_ImgFreeze${DATE}.csv
  #check
  cut -d, -f2 Harmony_FreesurferDKTatlas_rh_${IDP}_ImgFreeze${DATE}.csv > test1
  cut -d, -f2 Harmony_FreesurferDKTatlas_lh_${IDP}_ImgFreeze${DATE}.csv > test2
  echo "any diffs between left and right wrt subjects?"
  diff test1 test2

  #clean up intermediate files
  rm -f temprh templh test1 test2
  rm -f Harmony_FreesurferDKTatlas_rh_* Harmony_FreesurferDKTatlas_lh_*
  echo "Standardizing variable names and study strings..."
  bash ${TOOLS}/standardize.sh Harmony_FreesurferDKTatlas_${IDP}_ImgFreeze${DATE}.csv
  echo "writing aggregated aparc DKTatlas ${IDP} stats file to $OUTFINALDIR/cortical_${IDP}_DKT_${DATE}.csv" 
  cp Harmony_FreesurferDKTatlas_${IDP}_ImgFreeze${DATE}.csv $OUTFINALDIR/cortical_${IDP}_DKT_${DATE}.csv

echo ""
echo "Changing back to script launch directory..."
popd
echo "DONE"
echo "****************"






