Path="/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot"
ClusterResultFolder="$Path"/ForFreeSurfer/Results/"R_finalcluster_kmeans_initMARKOVMACAQUE26X83_fcMRI_fDTI_iDTI_avg_wtMARKOVMACAQUE26X83_matrix2_3mmROIs_rho"
#SubfolderSTRING="ClusterImages ClusterImages_pd ClusterMetrics ClusterMetrics_pd fcClusterImages fcClusterMetrics"
#OrderedRegionSTRING="???_not_used Markov_STPr Markov_TemporalPole Markov_STPi Markov_Peri Markov_Entorhinal Markov_PBr Markov_PGa Markov_TE Markov_IPa MEDIAL.WALL Markov_10 Markov_14 Markov_FST Markov_13 Markov_32 Markov_V2 Markov_V4 Markov_V4t Markov_TH-TF Markov_Ins Markov_MB Markov_OPRO Markov_12 Markov_V1 Markov_V3 Markov_MT Markov_TEO Markov_MST Markov_STPc Markov_Piriform Markov_25 Markov_LB Markov_AuditoryCore Markov_11 Markov_OPAI Markov_24a Markov_45A Markov_24b Markov_24c Markov_V3A Markov_Prostriate Markov_PBc Markov_2-1 Markov_9-46v Markov_9 Markov_46v Markov_3 Markov_45B Markov_23 Markov_2 Markov_S2 Markov_ProM Markov_1 Markov_F4 Markov_F5 Markov_44 Markov_DP Markov_Tpt Markov_Gu Markov_46d Markov_F1 Markov_8A Markov_PIP Markov_PO Markov_7A Markov_7B Markov_LIP Markov_VIP Markov_Pgm Markov_29-30 Markov_9-46d Markov_8B Markov_MIP Markov_31 Markov_2Ve Markov_AIP Markov_F7 Markov_5 Markov_24d Markov_F2 Markov_F6 Markov_F3 Markov_PECg"
SubfolderSTRING="ClusterImages ClusterImages_pd ClusterMetrics ClusterMetrics_pd"
OrderedRegionSTRING="???_not_used Markov_STPr Markov_TemporalPole Markov_STPi Markov_PBr Markov_Peri Markov_Entorhinal Markov_PGa Markov_TE Markov_IPa MEDIAL.WALL Markov_Ins Markov_MB Markov_10 Markov_14 Markov_V2 Markov_FST Markov_TH-TF Markov_Piriform Markov_13 Markov_32 Markov_V1 Markov_V4 Markov_V3 Markov_V4t Markov_MT Markov_TEO Markov_STPc Markov_LB Markov_OPRO Markov_25 Markov_12 Markov_MST Markov_AuditoryCore Markov_11 Markov_OPAI Markov_24a Markov_45A Markov_24b Markov_24c Markov_Prostriate Markov_PBc Markov_9-46v Markov_9 Markov_V3A Markov_2-1 Markov_3 Markov_45B Markov_46v Markov_2 Markov_ProM Markov_44 Markov_23 Markov_S2 Markov_F4 Markov_DP Markov_1 Markov_Gu Markov_F5 Markov_46d Markov_PIP Markov_Tpt Markov_F1 Markov_8A Markov_PO Markov_7A Markov_7B Markov_LIP Markov_8B Markov_VIP Markov_Pgm Markov_31 Markov_29-30 Markov_9-46d Markov_MIP Markov_2Ve Markov_AIP Markov_5 Markov_F7 Markov_24d Markov_F2 Markov_F6 Markov_F3 Markov_PECg"
NumRegions="84"
for Subfolder in $SubfolderSTRING ; do
  i=1
  while [ $i -le $NumRegions ] ; do
    Region=`echo $OrderedRegionSTRING | cut -d " " -f $i`
    echo "$Region"
    mv "$ClusterResultFolder"/"$Subfolder"/Cluster_"$i".metric "$ClusterResultFolder"/"$Subfolder"/Cluster_"$Region".metric
    i=`echo "$i + 1" | bc`
  done
done
