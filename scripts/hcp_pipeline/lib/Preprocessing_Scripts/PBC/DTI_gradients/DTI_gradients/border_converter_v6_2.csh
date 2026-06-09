#!/bin/sh

###############################################################################
###   This script converts the cartesian analysis grid border file into a   ###
###   plaintext scriptable format                                           ###
###############################################################################

subject=$1
input=$2
outExt=.txt
dir=$3
resort=$4

for k in $subject
do
	sed '/BeginHeader/,/EndHeader/d' $dir/$input > $dir/${input}.body
	
	awk ' /Grid/{print $3}' $dir/${input}.body > $dir/cc_temp_grid_coords

	cat $dir/${input}.body | awk ' {if (NF==6) {print $3,$4,$5}}' > $dir/cc_temp_volume_coords

	paste $dir/cc_temp_grid_coords $dir/cc_temp_volume_coords > $dir/cc_temp_$k$outExt
	
	if [ $resort -eq 1 ]
	then
		sed -e 's/^[^>]*Grid_//' -e 's/_/ /g' $dir/cc_temp_$k$outExt | expand -t1 | sort -n > $dir/$2$outExt
	else
		sed -e 's/^[^>]*Grid_//' -e 's/_/ /g' $dir/cc_temp_$k$outExt | expand -t1 > $dir/$2$outExt
	fi
rm $dir/cc_temp*
rm $dir/${input}.body
	
done
exit
