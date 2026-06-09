function [zmat] = functional_connectivity_boxcar(dir,results) %Might as well add some boxcar parameters here
    allgreymattertcs = load([dir '/ForFreeSurfer/Results/' results '_tcs']);
    allgreymattertcs = allgreymattertcs.allgreymattertcs; %This timecourse will have all runs in it, so you will have to consider that
    Dimensions = load([dir '/ForFreeSurfer/Results/' results '_dims']);
    Dimensions = Dimensions.Dimensions; %Dimensions(1) = number of left surface nodes, Dimensions(2) = number of left subcortical voxels, Dimensions(3) = number of right surface nodes, Dimensions(4) = number of right subcortical voxels
    
    boxcartcs = allgreymattertcs; %test to make data for Jon
    
    %Loops to generate boxcartcs from allgreymattertcs
    
            %Generate functional connectivity maps for all grey matter voxels
            rhomat = single(corrcoef(boxcartcs));
            %Z transform data
            zmat = FisherTransform(rhomat);
            clear rhomat

            fcsL = zmat(:,1:Dimensions(1));
            fcsR = zmat(:,Dimensions(1) + Dimensions(2) + 1:Dimensions(1) + Dimensions(2) + Dimensions(1));
            clear zmat

            %Correlate Connectivity Patterns and Save Correlation Matrix for
            %Gradients of the Left Surface
            rhomat = corrcoef(fcsL);
            outputfilename = [dir '/ForFreeSurfer/Results/L_' results '_Results/L_rhomat']; %<--Need some convention for the boxcars
            save(gifti(rhomat),[outputfilename '.gii'],'ExternalFileBinary');
            clear rhomat

            %Correlate Connectivity Patterns and Save Correlation Matrix for
            %Gradients of the Right Surface
            rhomat = corrcoef(fcsR);
            outputfilename = [dir '/ForFreeSurfer/Results/R_' results '_Results/R_rhomat']; %<--Need some convention for the boxcars
            save(gifti(rhomat),[outputfilename '.gii'],'ExternalFileBinary');

            clear fcsL fcsR rhomat
            
    %end boxcar loops
    
end
        
        