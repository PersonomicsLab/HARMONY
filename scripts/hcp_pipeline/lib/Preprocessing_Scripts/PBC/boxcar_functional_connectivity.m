function boxcar_functional_connectivity(dir,results,subject,meshname,sigma)
%This script generates boxcarred timecourses of surface nodes and subcortical voxels, 
%calculates correlation maps from these boxcarred timecourses, and calculates the correlation
%of these correlation maps for subsequent gradient calculation

%Load in timecourses
load([dir '/ForFreeSurfer/Results/' results '_tcs'],'allgreymattertcs');
load([dir '/ForFreeSurfer/Results/' results '_dims'],'Dimensions'); %Dimensions(1) = number of left surface nodes, Dimensions(2) = number of left subcortical voxels, Dimensions(3) = number of right surface nodes, Dimensions(4) = number of right subcortical voxels
    
startframe = {1;129;257;385};
framelength = 128;
FWHM = 16;
gaussfunc = gaussmaker(FWHM);
boxcar = length(gaussfunc);
interval = 1;
numboxcar = floor((framelength-boxcar)/interval)+1;

for t = 1:length(startframe)
    
    for i = 1:numboxcar
        
        RAND=randi(10000);
        
        beginboxcar = (((i*interval)-interval)+startframe{t});
        endboxcar = (((i*interval)-interval)+startframe{t}+boxcar-1);
        
        %Create a boxcar from the original timecourse
        allgreymattertcs_boxcar = allgreymattertcs(beginboxcar:endboxcar,:);
        
        %Weight boxcar with gaussian function
        allgreymattertcs_boxcar = bsxfun(@times,allgreymattertcs_boxcar',gaussfunc);
        
        %Generate functional connectivity maps for all grey matter voxels
        rhomat = single(corrcoef(allgreymattertcs_boxcar'));
        
        %Z transform data
        zmat = FisherTransform(rhomat);
        clear rhomat
        
        fcsL = zmat(:,1:Dimensions(1));
        fcsR = zmat(:,Dimensions(1) + Dimensions(2) + 1:Dimensions(1) + Dimensions(2) + Dimensions(1));
        clear zmat
      
        %Boxcar name
        if (beginboxcar) < 10
            boxcarname = ['boxcar00' num2str(beginboxcar) 'to' num2str(endboxcar) '_num' num2str(i)];
        elseif (beginboxcar) < 100
            boxcarname = ['boxcar0' num2str(beginboxcar) 'to' num2str(endboxcar) '_num' num2str(i)];
        else
            boxcarname = ['boxcar' num2str(beginboxcar) 'to' num2str(endboxcar) '_num' num2str(i)];
        end
        
        %Correlate Connectivity Patterns and Save Correlation Matrix for
        %Gradients of the Left Surface
        rhomat = corrcoef(fcsL);
        outputfilename = ['funccon_corr_zmap_' boxcarname];
        unix(['mkdir -p /scratch/glasserm/boxcar' num2str(RAND) '/ForFreeSurfer/Results/L_' results '_Results/']);
        %cd([dir '/ForFreeSurfer/Results/R_' results '_Results'])
        cd(['/scratch/glasserm/boxcar' num2str(RAND)  '/ForFreeSurfer/Results/L_' results '_Results']);
        save(gifti(rhomat),[outputfilename '.gii'],'ExternalFileBinary');
         
        %unix(['/media/2TBB/Connectome_Project/Scripts/CalculateGradientOnSuperComputerBoxcar.sh ' dir ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/L_' results '_Results false ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.' meshname 'k_fs_LR.topo.gii ' sigma]); 
        unix(['/media/2TBB/Connectome_Project/Scripts/CalculateGradientOnSuperComputerBoxcar.sh ' dir ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/L_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/L_' results '_Results false ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.L.' meshname 'k_fs_LR.topo.gii ' sigma ' ' num2str(RAND)]);
        clear rhomat

        RAND=randi(10000);

        %Correlate Connectivity Patterns and Save Correlation Matrix for
        %Gradients of the Right Surface
        rhomat = corrcoef(fcsR);
        outputfilename = ['./funccon_corr_zmap_' boxcarname];
        unix(['mkdir -p /scratch/glasserm/boxcar' num2str(RAND) '/ForFreeSurfer/Results/R_' results '_Results/']);
        %cd([dir '/ForFreeSurfer/Results/R_' results '_Results'])
        cd(['/scratch/glasserm/boxcar' num2str(RAND)  '/ForFreeSurfer/Results/R_' results '_Results']);
        save(gifti(rhomat),[outputfilename '.gii'],'ExternalFileBinary');
        
        %unix(['/media/2TBB/Connectome_Project/Scripts/CalculateGradientOnSuperComputerBoxcar.sh ' dir ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/R_' results '_Results false ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.' meshname 'k_fs_LR.topo.gii ' sigma]);
        unix(['/media/2TBB/Connectome_Project/Scripts/CalculateGradientOnSuperComputerBoxcar.sh ' dir ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname ' ForFreeSurfer/Results/R_' results '_Results/funccon_corr_zmap_' boxcarname '.metric boxcar ForFreeSurfer/Results/R_' results '_Results false ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.midthickness.' meshname 'k_fs_LR.coord.gii ForFreeSurfer/fsaverage_LR' meshname 'k/' subject '.R.' meshname 'k_fs_LR.topo.gii ' sigma ' ' num2str(RAND)]);
        
        clear fcsL fcsR rhomat
       
    end
end
        
        