todate=`date +%Y%m%d`
DATE=$todate

TOOLS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/unharmonized/tools"
#INROOT IS THE TEMPORARY DIRECTORY CONTAINING THE STUDY SPECIFIC FILES
INROOT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/aseg"
STUDIES="ANXPE HCP_1200 HCD HCA STACT BANDA MDD"
MODEL="HCD" #for the header
OUTFINALDIR="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/idps/unharmonized/structural"
OUTFINAL="subcortical_volume_FS_${DATE}.csv"

echo "****************"
echo "START"

for i in $STUDIES
do
	echo $i
	bash ./run_asegstats2table.sh $i $INROOT
done


echo ""
echo "Aggregating ASEG stats..."
echo ""
echo "pwd = $PWD"
echo "changing working directory to temporary output location"
pushd $INROOT

for STUDY in $STUDIES 
do
while IFS=, read -r line; do
  echo "$STUDY,$line"
  done < $STUDY/asegstats_${STUDY}_${DATE}.csv | tail -n +2 > temp$STUDY
done

head -1 CCF_${MODEL}_STG/asegstats_* > asegheader
echo "study,$(cat asegheader)" > newheader

cat newheader temp*  > ImgTemp

#this is a check to make sure there are no missing...use to check file sizes...no dropping expected
awk '{count = gsub(/,/, "&"); if (count >= 67) print $0}' ImgTemp > ImgTemp2 #$OUTFINALDIR/$OUTFINAL 
echo ""
echo "Not expecting any missing data.  Check!..."
echo "count before dropping empty rows -"
wc ImgTemp
echo "count after dropping empty rows -"
wc ImgTemp2
echo " "

#cleanup
#rm -f asegheader newheader temp* ImgTemp
rm -f temp* ImgTemp

echo "Standardizing variable names and study strings..."
bash ${TOOLS}/standardize.sh ImgTemp2
mv ImgTemp2 $OUTFINALDIR/$OUTFINAL 
echo "writing final aggregated ASEG stats file: $OUTFINALDIR/$OUTFINAL" 

echo "Changing back to script launch directory..."

popd

echo ""
echo "DONE"
echo "****************"




