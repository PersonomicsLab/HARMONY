numvox=2663
i=1
MERGESTRING=""

while [ $i -le $numvox ] ; do     if [ $i -le 9 ] ; then       Zeroes="000";     elif [[ $i -ge 10 && $i -le 99 ]] ; then       Zeroes="00";     elif [[ $i -ge 100 && $i -le 999 ]] ; then       Zeroes="0";     elif [ $i -ge 1000 ] ; then       Zeroes=""; fi; caret_command -volume-roi-gradient CorrVoxels/Vol"$Zeroes""$i".nii.gz ../../ROIs/L_Thalamus_ROI.1.5.nii.gz GradVoxels/Vol"$Zeroes""$i".nii.gz 3; MERGESTRING=`echo "$MERGESTRING""GradVoxels/Vol""$Zeroes""$i"".nii.gz "`; i=`echo "$i + 1" | bc` ; done

fslmerge -t Grads.nii.gz $MERGESTRING
fslmaths Grads.nii.gz -Tmean AvgGrads.nii.gz


