Path="/media/1TB/Pittsburgh_Competition/Subject1"
DiffusionResultFolder="_FreeSurferWhiteMatter_Results_volume_pd3f"
fcMRIResultFolder="_fcMRI_Results_Day1"
if [ ! -z $1 ] ; then
  HemisphereSTRING=$1
else
  HemisphereSTRING="L R"
fi
echo "Analyzing ""$HemisphereSTRING"

for Hemisphere in $HemisphereSTRING ; do
  Results="$Hemisphere""$fcMRIResultFolder"
  for Folder in Metrics CorrMetrics ; do
    DIR=`pwd`
    cd "$Path"/ForFreeSurfer/Results/"$Results"/"$Folder"
      jar -cf "$Path"/ForFreeSurfer/Results/"$Results"/"$Folder".gar * 
    cd $DIR
  done
  Results="$Hemisphere""$DiffusionResultFolder"
  for Folder in CorrMetricsf_direct CorrMetricsf_indirect CorrMetricsi_direct CorrMetricsi_indirect Metricsf_direct Metricsf_indirect Metricsi_direct Metricsi_indirect ; do
    DIR=`pwd`
    cd "$Path"/ForFreeSurfer/Results/"$Results"/"$Folder"
      jar -cf "$Path"/ForFreeSurfer/Results/"$Results"/"$Folder".gar * 
    cd $DIR
  done
done
