function fcMRISurfaceGradients(dir,results,subject,meshname,sigma,meshnumber,leftsubcortical,rightsubcortical)
%This script generates boxcarred timecourses of surface nodes and subcortical voxels, 
%calculates correlation maps from these boxcarred timecourses, and calculates the correlation
%of these correlation maps for subsequent gradient calculation

%Load in timecourses
%load([dir '/ForFreeSurfer/Results/' results '_tcs'],'allgreymattertcs');
%load([dir '/ForFreeSurfer/Results/' results '_dims'],'Dimensions'); %Dimensions(1) = number of left surface nodes, Dimensions(2) = number of left subcortical voxels, Dimensions(3) = number of right surface nodes, Dimensions(4) = number of right subcortical voxels
Dimensions = [meshnumber leftsubcortical meshnumber rightsubcortical];    
        
%RAND=randi(10000);

%Generate functional connectivity maps for all grey matter voxels
%rhomat = single(corrcoef(allgreymattertcs));

%Z transform data
%zmat = FisherTransform(rhomat);
%clear rhomat

gii = gifti([dir '/ForFreeSurfer/Results/' results '.gii']);
gii = gii.cdata;

fcsL = gii(:,1:Dimensions(1));
fcsR = gii(:,Dimensions(1) + Dimensions(2) + 1:Dimensions(1) + Dimensions(2) + Dimensions(1));
%save([dir '/ForFreeSurfer/Results/' results],'zmat');
clear gii


%boxcarname= '1';
%Correlate Connectivity Patterns and Save Correlation Matrix for
%Gradients of the Left Surface
rhomat = corrcoef(fcsL);
%outputfilename = ['funccon_corr_zmap_' boxcarname];
%unix(['mkdir -p /scratch/glasserm/boxcar' num2str(RAND) '/ForFreeSurfer/Results/L_' results '_Results/']);
cd([dir '/ForFreeSurfer/Results/' results '_Results'])
%cd(['/scratch/glasserm/boxcar' num2str(RAND)  '/ForFreeSurfer/Results/L_' results '_Results']);
save(gifti(rhomat),'L_Corrs.gii','ExternalFileBinary');
unix(['caret_command -metric-gradient-all ' dir '/ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.midthickness.' meshname 'k_fs_LR.coord.gii ' dir '/ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.' meshname 'k_fs_LR.topo.gii L_Corrs.gii L_Grads.gii true ' sigma ' true -WRITE-FILE-FORMAT-METRIC XML_EXTERNAL_BINARY']);
gii = gifti('L_Grads.gii');
gii = gii.cdata;
meangrad = mean(gii,2);
giftimetricsave(gifti(meangrad),['L_AvgGrads.' meshname 'k_fs_LR'],['L_' subject '_' results '_Avg_Gradient']);
clear rhomat fcsL gii

rhomat = corrcoef(fcsR);
save(gifti(rhomat),'R_Corrs.gii','ExternalFileBinary');
unix(['caret_command -metric-gradient-all ' dir '/ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.midthickness.' meshname 'k_fs_LR.coord.gii ' dir '/ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.' meshname 'k_fs_LR.topo.gii R_Corrs.gii R_Grads.gii true ' sigma ' true -WRITE-FILE-FORMAT-METRIC XML_EXTERNAL_BINARY']);
gii = gifti('R_Grads.gii');
gii = gii.cdata;
meangrad = mean(gii,2);
giftimetricsave(gifti(meangrad),['R_AvgGrads.' meshname 'k_fs_LR'],['R_' subject '_' results '_Avg_Gradient']);
clear rhomat fcsR gii


%unix(['/media/2TBB/Connectome_Project/Scripts/CalculateGradientOnSuperComputerBoxcar.sh ' dir ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/L_' results '_Results false ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.' meshname 'k_fs_LR.topo.gii ' sigma]); 
%unix(['/media/2TBA/PetersenCollaberation/Scripts/CalculateGradientOnSuperComputerShort.sh ' dir ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/L_' results '_Results true ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.' meshname 'k_fs_LR.topo.gii ' sigma ' ' num2str(RAND)]);
%clear rhomat

%RAND=randi(10000);

%Correlate Connectivity Patterns and Save Correlation Matrix for
%Gradients of the Right Surface
%rhomat = corrcoef(fcsR);
%outputfilename = ['./funccon_corr_zmap_' boxcarname];
%unix(['mkdir -p /scratch/glasserm/boxcar' num2str(RAND) '/ForFreeSurfer/Results/R_' results '_Results/']);
%cd([dir '/ForFreeSurfer/Results/R_' results '_Results'])
%cd(['/scratch/glasserm/boxcar' num2str(RAND)  '/ForFreeSurfer/Results/R_' results '_Results']);
%save(gifti(rhomat),[outputfilename '.gii'],'ExternalFileBinary');

%unix(['/media/2TBB/Connectome_Project/Scripts/CalculateGradientOnSuperComputerBoxcar.sh ' dir ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/R_' results '_Results false ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.' meshname 'k_fs_LR.topo.gii ' sigma]);
%unix(['/media/2TBA/PetersenCollaberation/Scripts/CalculateGradientOnSuperComputerShort.sh ' dir ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/R_' results '_Results true ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.' meshname 'k_fs_LR.topo.gii ' sigma ' ' num2str(RAND)]);

%clear fcsL fcsR rhomat
end       
  
        