#final clean up to standardize names and strings
INFILE=$1 


sed 's/HCP_1200/HCP1200/g' $INFILE > $INFILE.1
sed 's/CCF_HCD_STG/HCD/g' $INFILE.1 > $INFILE.2
sed 's/CCF_ANXPE_STG/DAM/g' $INFILE.2 > $INFILE.3
sed 's/CCF_BANDA_STG/BANDA/g' $INFILE.3 > $INFILE.4
sed 's/CCF_MDD_STG/MDD/g' $INFILE.4 > $INFILE.5
sed 's/CCF_STACT_STG/DES/g' $INFILE.5 > $INFILE.6
sed 's/CCF_HCA_STG/HCA/g' $INFILE.6 > $INFILE.7

sed 's/ANXPE/DAM/g' $INFILE.7 > $INFILE.8
sed 's/STACT/DES/g' $INFILE.8 > $INFILE.9






#fix the header
#shouldn't be anything but MR ids here, even though MR id is the same as subject for some studies
#make header lower case for NDA and replace - with _
head -1 $INFILE.9 > $INFILE.header
tail -n +2 $INFILE.9 > $INFILE.body
tr '[:upper:]' '[:lower:]' < $INFILE.header > $INFILE.header2
sed -i 's/-/_/g' $INFILE.header2
sed -i 's/,subject,/,mr_id,/g' $INFILE.header2
sed -i 's/session/mr_id/g' $INFILE.header2
cat $INFILE.header2 $INFILE.body > $INFILE

#cleanup
rm $INFILE.* 

