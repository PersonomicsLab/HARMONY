function [mat] = functional_connectivity_seedmask(dir,hemispheresSTRING,results,InputName,SeedMask)
%Generate functional connectivity maps for all seed ROIs

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    timevol = niigzopen([dir '/FromAlex/' InputName '_3']);

matlabpool open 
for h = 1:length(hemispheres(:,1))
    
    resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];    
    %mkdir(resultdir)
    
    %Load seed positions
    %node_atlas = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/Midthickness_IJKfromXYZ_3mm']);
    %X = node_atlas.IJK(:,1);
    %Y = node_atlas.IJK(:,2);
    %Z = node_atlas.IJK(:,3);
    
    Seeds = niigzopen([dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) '_' SeedMask '_ROI']);
    Seedsind = find(Seeds.img>0);
    [X Y Z] = ind2sub(size(Seeds.img),Seedsind);
    
    %X = X-1;
    %Y = Y-1;
    %Z = Z-1;
    
    %Load in mask voxel positions
    fcMRI_Mask = niigzopen([dir '/FromAlex/glm_atlas_mask_333_3']);
    mask = fcMRI_Mask.img;
    maskind = find(mask>0);
    [Xmask Ymask Zmask] = ind2sub(size(mask),maskind);
    
    %Xmask = Xmask-1;
    %Ymask = Ymask-1;
    %Zmask = Zmask-1;
    
    %Generate fc map for each seed ROI, as well as mat file of seeds x mask positions 
    fcMRIs_mat = zeros(length(X(:,1)),length(maskind));
    parfor i = 1:length(X(:,1))
    %for i = 1:length(X(:,1))
        i
        fcMRI = fcMRI_Mask;
        fcMRI.img = zeros(size(fcMRI.img));
        fcMRI_mat = zeros(1,length(maskind));
        timecourse = reshape(timevol.img(X(i),Y(i),Z(i),:),1,length(timevol.img(1,1,1,:)))';
              
        for j = 1:length(maskind)
            
            timevolcourse = reshape(timevol.img(Xmask(j),Ymask(j),Zmask(j),:),1,length(timevol.img(1,1,1,:)))';
            r = corr(timecourse,timevolcourse);
            z = FisherTransform(r);
            fcMRI.img(Xmask(j),Ymask(j),Zmask(j)) = z;
            fcMRI_mat(j) = z;
            
        end
        
        fcMRIs_mat(i,:) = fcMRI_mat;
        fcMRIname = [resultdir '/Voxels2/Voxel' num2str(i) '__' num2str(X(i)-1) '_' num2str(Y(i)-1) '_' num2str(Z(i)-1)];
        niigzsave(fcMRI,fcMRIname);
        
    end
    
    fcMRIs_matname = [resultdir '/fcMRI_matrix2'];
    save(fcMRIs_matname,'fcMRIs_mat','-v7.3');
   
end
end
        
        