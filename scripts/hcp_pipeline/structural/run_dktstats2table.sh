# Script for pulling together the data in lh and rh.aparc.DKTatlas.stats
# Use FS 7.X, for which 'aparcstats2table
module load freesurfer/7.4.1 python/3.10.9
todate=`date +%Y%m%d`
SCRIPTDIR=$PWD
STUDY=$1 #ANXPE
SUBJLISTS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/subject_lists"
#OUTROOT IS THE LOCATION OF THE TEMPORARY DIRECTORY FOR CREATING STUDY-SPECIFIC FILES
OUTROOT="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/DKT"
CINAB="/ceph/intradb/archive/CinaB/CCF_${STUDY}_STG"
#OUTFILE DEFINED LATER

echo ""
echo "tabulating APARC stats for $STUDY..."
echo "" 

# Check if $STUDY is one of the specified values
if [[ "$STUDY" == "HCA" || "$STUDY" == "HCD" || "$STUDY" == "ANXPE" || "$STUDY" == "MDD" || "$STUDY" == "BANDA" || "$STUDY" == "STACT" ]]; then
    PROJDIR="${CINAB}"
    OUTDIR="$OUTROOT/${STUDY}"
fi

#note that HCP_1200 currently points to the old stuff--HCP_1200 will need to rerun through pipelines in order to produce DKT atlas.  
if [ "$STUDY" = "HCP_1200" ]; then
    PROJDIR="/ceph/hcpdb/packages/unzip/${STUDY}"
    OUTDIR="$OUTROOT/${STUDY}"
fi

if [[ "$STUDY" == "HCA" || "$STUDY" == "HCD" || "$STUDY" == "HCP_1200" ]]; then
        sessions=$(cat "$SUBJLISTS/${STUDY}Controls")
fi

if [[ "$STUDY" == "ANXPE" || "$STUDY" == "MDD" || "$STUDY" == "BANDA" || "$STUDY" == "STACT" ]]; then
    sessions=$(ls $PROJDIR)
fi



#make directory if it doesn't exist.  clean up old files in the outdir
mkdir -p $OUTDIR
echo "PWD: $PWD"
echo "Changing directory to"
pushd $PROJDIR

OUTFILE=_aparc_stats_${STUDY}_$todate

inputStr=""
for sess in $sessions; do
    statsfile="${PROJDIR}/${sess}/T1w/${sess}" 
    #echo $statsfile
    if [ -e $statsfile ]; then
	inputStr+="$statsfile "
    fi
done

#echo "inputStr=$inputStr"

# Gather the stats
aparcstats2table --subjects $inputStr --hemi lh --meas thickness --parc=aparc.DKTatlas --delimiter=comma --tablefile=${OUTDIR}/lh${OUTFILE}_thickness
aparcstats2table --subjects $inputStr --hemi lh --parc=aparc.DKTatlas --delimiter=comma --tablefile=${OUTDIR}/lh${OUTFILE}_area
aparcstats2table --subjects $inputStr --hemi lh --parc=aparc.DKTatlas --meas volume --delimiter=comma --tablefile=${OUTDIR}/lh${OUTFILE}_volume
aparcstats2table --subjects $inputStr --hemi rh --parc=aparc.DKTatlas --meas thickness --delimiter=comma --tablefile=${OUTDIR}/rh${OUTFILE}_thickness
aparcstats2table --subjects $inputStr --hemi rh --parc=aparc.DKTatlas --delimiter=comma --tablefile=${OUTDIR}/rh${OUTFILE}_area
aparcstats2table --subjects $inputStr --hemi rh --parc=aparc.DKTatlas --meas volume --delimiter=comma --tablefile=${OUTDIR}/rh${OUTFILE}_volume

echo "Returning to directory"
popd

echo "Cleanup MR ID"
#use the thickness file to extract MR id (any file will have worked just grabbing id)
cut -d',' -f1 ${OUTDIR}/rh_aparc_stats_*_thickness | cut -d'/' -f7 > ${OUTDIR}/subs
sed -i 's/rh.aparc.DKTatlas.thickness/FFF/g' ${OUTDIR}/subs
sed 's/_MR//g' ${OUTDIR}/subs > ${OUTDIR}/src_subj_id.csv
sed -i 's/_V1//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/_V2//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/_V3//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/_BL//g' ${OUTDIR}/src_subj_id.csv
#sed -i 's/e_/e/' ${OUTDIR}/src_subj_id.csv
#sed -i 's/s_/s/' ${OUTDIR}/src_subj_id.csv
#sed -i 's/k_/k/' ${OUTDIR}/src_subj_id.csv
#sed -i 's/h_/h/' ${OUTDIR}/src_subj_id.csv
sed -i 's/_01//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/_02//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/_03//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/_04//g' ${OUTDIR}/src_subj_id.csv
sed -i 's/e/e_/' ${OUTDIR}/src_subj_id.csv
sed -i 's/s/s_/' ${OUTDIR}/src_subj_id.csv
sed -i 's/k/k_/' ${OUTDIR}/src_subj_id.csv
sed -i 's/h/h_/' ${OUTDIR}/src_subj_id.csv

sed -i 's/FFF/src_subject_id/' ${OUTDIR}/src_subj_id.csv
sed -i 's/FFF/mr_id/g' ${OUTDIR}/subs

#replace the first column of output with this new column
for i in `ls ${OUTDIR}/`
  do cut -d',' -f2- $OUTDIR/$i > $OUTDIR/$i.simple 
done


rm -f ${OUTDIR}/subs.simple ${OUTDIR}/src_subj_id.csv.simple


for i in `ls ${OUTDIR}/*simple` 
  do paste -d',' ${OUTDIR}/src_subj_id.csv $OUTDIR/subs $i > $i.csv 
  echo "writing to $i.csv"
done

#lots of intermediate files to clean up
rm -f $OUTDIR/*area $OUTDIR/*thickness $OUTDIR/*volume $OUTDIR/*.simple $OUTDIR/subs ${OUTDIR}/src_subj_id.csv
#echo ""

