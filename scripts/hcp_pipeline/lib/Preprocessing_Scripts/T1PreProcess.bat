WORKINGDATAPATH="/media/2TBB/Connectome_Project/mb_11_13_09" #Needs to be absolute
NumberOfBiasIterations="4"
#MaxSusanDiff="50" #Wash U 3T
MaxSusanDiff="10" #U Minn 7T


#Do T1 prepreccessing using nudge rotated input: brain extraction, motion correction and averaging, bias correction, noise reduction, and contrast enhancement (squaring)
#Outputs are T1Struct_With_Skull.nii.gz, T1Struct_With_Bias.nii.gz, T1Struct_With_Noise.nii.gz, T1Struct_Without_Contrast_Enhancement.nii.gz, T1Struct
function Preprocess_T1 {
echo "Preprocessing T1"
if [ ! -e "$WORKINGDATAPATH"/data/xfms ] ; then
  mkdir -p "$WORKINGDATAPATH"/data/xfms
fi

flirt -searchrx -30 30 -searchry -30 30 -searchrz -30 30 -in "$WORKINGDATAPATH"/T1/CutFOVT1.nii.gz -ref "$WORKINGDATAPATH"/../WashUAtlas/TRIO_Y_NDC_111.nii.gz -omat "$WORKINGDATAPATH"/data/xfms/str2standard.mat -out "$WORKINGDATAPATH"/T1/data1r
bet2 "$WORKINGDATAPATH"/T1/data1r "$WORKINGDATAPATH"/T1/T1Struct_With_Bias -r 100 -f .4 -g 0 #was .25 -r was 95
cp "$WORKINGDATAPATH"/T1/T1Struct_With_Bias.nii.gz "$WORKINGDATAPATH"/data/T1Struct_With_Bias.nii.gz
cp "$WORKINGDATAPATH"/T1/data1r.nii.gz "$WORKINGDATAPATH"/T1/T1Struct_With_Skull.nii.gz
cp "$WORKINGDATAPATH"/T1/T1Struct_With_Skull.nii.gz "$WORKINGDATAPATH"/data/T1Struct_With_Skull.nii.gz
cp "$WORKINGDATAPATH"/T1/T1Struct_With_Bias.nii.gz "$WORKINGDATAPATH"/T1/T1Struct.nii.gz 
cp "$WORKINGDATAPATH"/T1/T1Struct_With_Skull.nii.gz "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz 
BiasSTRING=""
rmSTRING="" 
z=1
while [ $z -le $NumberOfBiasIterations ] ; do
  fast --nopve -O 0 -I 4 -b -o "$WORKINGDATAPATH"/T1/T1Struct "$WORKINGDATAPATH"/T1/T1Struct.nii.gz
  fslmaths "$WORKINGDATAPATH"/T1/T1Struct -div "$WORKINGDATAPATH"/T1/T1Struct_bias.nii.gz "$WORKINGDATAPATH"/T1/T1Struct.nii.gz
  fslmaths "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz -div "$WORKINGDATAPATH"/T1/T1Struct_bias.nii.gz "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz
  cp "$WORKINGDATAPATH"/T1/T1Struct_bias.nii.gz "$WORKINGDATAPATH"/data/T1Struct_Bias_Iteration_"$z".nii.gz
  BiasSTRING=`echo "$BiasSTRING"" -div ""$WORKINGDATAPATH""/data/T1Struct_Bias_Iteration_""$z"".nii.gz"`
  rmSTRING=`echo "$rmSTRING"" ""$WORKINGDATAPATH""/data/T1Struct_Bias_Iteration_""$z"".nii.gz"`
  z=`echo "$z + 1" | bc`
done
fslmaths "$WORKINGDATAPATH"/data/T1Struct_With_Skull.nii.gz -bin $BiasSTRING "$WORKINGDATAPATH"/data/T1Struct_Bias_Field.nii.gz -odt float
rm "$WORKINGDATAPATH"/T1/T1Struct_bias.nii.gz $rmSTRING
cp "$WORKINGDATAPATH"/T1/T1Struct.nii.gz "$WORKINGDATAPATH"/data/T1Struct_With_Noise.nii.gz
susan "$WORKINGDATAPATH"/T1/T1Struct.nii.gz $MaxSusanDiff 1 3 0 0 "$WORKINGDATAPATH"/T1/T1Struct.nii.gz
fslmaths "$WORKINGDATAPATH"/T1/T1Struct.nii.gz -thr 1 "$WORKINGDATAPATH"/T1/T1Struct.nii.gz
cp "$WORKINGDATAPATH"/T1/T1Struct.nii.gz "$WORKINGDATAPATH"/data/T1Struct_Without_Contrast_Enhancement.nii.gz
Mean=`fslstats "$WORKINGDATAPATH"/T1/T1Struct -M`
fslmaths "$WORKINGDATAPATH"/T1/T1Struct.nii.gz -sqr -div $Mean "$WORKINGDATAPATH"/T1/T1Struct
cp "$WORKINGDATAPATH"/T1/T1Struct.nii.gz "$WORKINGDATAPATH"/data/T1Struct.nii.gz
cp "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz "$WORKINGDATAPATH"/data/T1StructSkull_With_Noise.nii.gz
susan "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz $MaxSusanDiff 1 3 0 0 "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz
cp "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz "$WORKINGDATAPATH"/data/T1StructSkull_Without_Contrast_Enhancement.nii.gz
fslmaths "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz -sqr -div $Mean "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz
cp "$WORKINGDATAPATH"/T1/T1StructSkull.nii.gz "$WORKINGDATAPATH"/data/T1StructSkull.nii.gz
echo "T1 Preprocessing Done"
}

Preprocess_T1 

