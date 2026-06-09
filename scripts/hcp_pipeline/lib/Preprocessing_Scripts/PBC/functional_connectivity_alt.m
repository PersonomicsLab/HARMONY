function [mat] = functional_connectivity_alt(varargin)
%Generate functional connectivity maps for all seed ROIs

hemispheres = ['L';'R'];
dir = '/media/1TB/Pittsburgh_Competition/Subject1/';
timevol = niigzopen([dir '/FromAlex/fcMRI_Preprocessed_Timecourse_3']);

%for h = 2:length(hemispheres(:,1))
for h = 1     
    resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRI_Results_new/fcVols'];    
    mkdir(resultdir)
    
    %Load seed positions
    node_atlas = load([dir '/FromAlex/' hemispheres(h,:) '_M_IJKfromXYZ_3mm.mat']);
    X = node_atlas.IJK(:,1);
    Y = node_atlas.IJK(:,2);
    Z = node_atlas.IJK(:,3);
    
    %Load in mask voxel positions
    fcMRI_Mask = niigzopen([dir '/FromAlex/glm_atlas_mask_333_3']);
    mask = fcMRI_Mask.img;
    maskind = find(mask==1);
    [Xmask Ymask Zmask] = ind2sub(size(mask),maskind);
    
    %Generate fc map for each seed ROI, as well as mat file of seeds x mask positions 
    fcMRIs_mat = zeros(length(X(:,1)),length(maskind));
    for i = 1:length(X(:,1))
        i
        fcMRI = fcMRI_Mask;
        fcMRI.img = zeros(size(fcMRI.img));
        fcMRI_mat = zeros(1,length(maskind));
        timecourse = GPUsingle(reshape(timevol.img(X(i)+1,Y(i)+1,Z(i)+1,:),1,length(timevol.img(1,1,1,:))));
        tic      
        for j = 1:length(maskind)
            
            timevolcourse = GPUsingle(reshape(timevol.img(Xmask(j)+1,Ymask(j)+1,Zmask(j)+1,:),1,length(timevol.img(1,1,1,:))));
            r = corr_gpu(timecourse,timevolcourse);
            z = FisherTransform(r);
            fcMRI.img(Xmask(j)+1,Ymask(j)+1,Zmask(j)+1) = z;
            fcMRI_mat(j) = z;
            clear timevolcourse
            
        end
        toc
        fcMRIs_mat(i,:) = fcMRI_mat;
        fcMRIname = [resultdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i)) '_alt'];
        niigzsave(fcMRI,fcMRIname);
        
    end
    
    fcMRIs_matname = [resultdir '/fcVol_mat'];
    save(fcMRIs_matname,'fcMRIs_mat');
   
end
end
        
        