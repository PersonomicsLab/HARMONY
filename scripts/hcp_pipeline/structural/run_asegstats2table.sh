# Script for pulling together the data in aseg.stats using FS's 'asegstats2table'
# makes use of the '--inputs' argument of 'asegstats2table'
# Use FS 7.X, for which 'asegstats2table' is Python 3 compatible
# run make_asegstructure.sh in this directory to aggregate across studies, harmonize names  and place in the final IDPs folder 

module load freesurfer/7.4.1 python/3.10.9
todate=`date +%Y%m%d`
SCRIPTDIR=$PWD
#STUDY=ANXPE
STUDY=$1
SUBJLISTS="/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/subject_lists"
#OUTROOT IS THE LOCATION OF THE TEMPORARY DIRECTORY FOR CREATING STUDY-SPECIFIC FILES
OUTROOT=$2 #"/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/aseg"
CINAB="/ceph/intradb/archive/CinaB/CCF_${STUDY}_STG"
OUTFILE="asegstats_${STUDY}_$todate.csv"

echo ""
echo "tabulating ASEG stats for $STUDY..."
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

mkdir -p $OUTDIR
echo "PWD: $PWD"
echo "Changing directory to"
pushd $PROJDIR

inputStr=""
for sess in $sessions; do
    statsfile="$PROJDIR/${sess}/T1w/${sess}/stats/aseg.stats"
    echo $statsfile
    if [ -e $statsfile ]; then
	inputStr+="$statsfile "
    fi
done

touch $OUTDIR/newsessionList.txt

#echo "inputStr=$inputStr"
echo "$inputStr" > $OUTDIR/hasstats
tr ' ' '\n' < $OUTDIR/hasstats | cut -d'/' -f7 | grep "\S" > $OUTDIR/subs
echo "session" > $OUTDIR/newsessionList.txt
cat $OUTDIR/subs >> $OUTDIR/newsessionList.txt

# Gather the stats
asegstats2table --inputs $inputStr --skip --delimiter=comma --tablefile=${OUTDIR}/tmp.csv

echo "Returning to directory"
popd
echo "Cleanup: assign MR id to first column of tmp.csv in place of integer and add src_subject_id for NDA and merging w nonimaging"
# Using --inputs in 'asegstats2table' results in an integer in the first column rather than the sess id
# So, replace the first column with the session id
# make sure your session list is created from the nonempty list of extracted data (from input str), not the total list of sessions
cut -d"," -f2- ${OUTDIR}/tmp.csv > ${OUTDIR}/tmp2.csv
sed 's/_MR//g' ${OUTDIR}/newsessionList.txt > ${OUTDIR}/src_subj_id.csv
sed -i 's/session/FFF/' ${OUTDIR}/src_subj_id.csv
sed -i 's/_BL//' ${OUTDIR}/src_subj_id.csv
sed -i 's/_V3//' ${OUTDIR}/src_subj_id.csv
sed -i 's/_V2//' ${OUTDIR}/src_subj_id.csv
sed -i 's/_V1//' ${OUTDIR}/src_subj_id.csv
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

paste -d"," ${OUTDIR}/src_subj_id.csv ${OUTDIR}/newsessionList.txt ${OUTDIR}/tmp2.csv > $OUTDIR/beta


# Some variable name replacements, to be more similar to what we used in Connectome DB for HCP-YA
# (still quite dissimilar though...)
echo "Harmonizing variables..."

sed -e "s/Left-/FS_L_/g" -e "s/Right-/FS_R_/g" -i $OUTDIR/beta
sed -e "s/lh/FS_L_/g" -e "s/rh/FS_R_/g" -i $OUTDIR/beta
sed -e "s/3rd-Ventricle/FS_3rdVent_Vol/" -e "s/4th-Ventricle/FS_4thVent_Vol/" -e "s/5th-Ventricle/FS_5thVent_Vol/" -i $OUTDIR/beta

echo "writing to $OUTFILE"
mv $OUTDIR/beta $OUTDIR/$OUTFILE

#cleanup workspace
rm -f $OUTDIR/hasstats $OUTDIR/newsessionList.txt $OUTDIR/tmp2.csv $OUTDIR/subs $OUTDIR/tmp.csv
echo ""



