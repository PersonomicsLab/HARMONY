function [mat] = functional_connectivity_new_batch_seedonly(dir,hemispheresSTRING,results,InputName)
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
    node_atlas = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/Midthickness_IJKfromXYZ_3mm']);
    X = node_atlas.IJK(:,1);
    Y = node_atlas.IJK(:,2);
    Z = node_atlas.IJK(:,3);
    
    %Load in mask voxel positions
    %fcMRI_Mask = niigzopen([dir '/FromAlex/glm_atlas_mask_333_3']);
    %mask = fcMRI_Mask.img;
    %maskind = find(mask==1);
    %[Xmask Ymask Zmask] = ind2sub(size(mask),maskind);
    
    %Generate fc map for each seed ROI, as well as mat file of seeds x mask positions 
    fcMRIs_mat = zeros(length(X(:,1)),length(X(:,1)));
    parfor i = 1:length(X(:,1))
        i
        %fcMRI = fcMRI_Mask;
        %fcMRI.img = zeros(size(fcMRI.img));
        fcMRI_mat = zeros(1,length(X(:,1)));
        timecourse = reshape(timevol.img(X(i)+1,Y(i)+1,Z(i)+1,:),1,length(timevol.img(1,1,1,:)))';
              
        for j = 1:length(X(:,1))
            
            timevolcourse = reshape(timevol.img(X(j)+1,Y(j)+1,Z(j)+1,:),1,length(timevol.img(1,1,1,:)))';
            r = corr(timecourse,timevolcourse);
            z = FisherTransform(r);
            %fcMRI.img(Xmask(j)+1,Ymask(j)+1,Zmask(j)+1) = z;
            fcMRI_mat(j) = z;
            
        end
        
        fcMRIs_mat(i,:) = fcMRI_mat;
        %fcMRIname = [resultdir '/Voxels2/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i))];
        %niigzsave(fcMRI,fcMRIname);
        
    end
    
    fcMRIs_matname = [resultdir '/fcMRI_matrix2_seedonly'];
    save(fcMRIs_matname,'fcMRIs_mat','-v7.3');
   
end
end
        
        