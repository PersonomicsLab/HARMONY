function [networkmat] = make_parcellation_mat(dir,hemispheresSTRING,results,kmeansfile)
%Convert a parcellation in a paint volume to a mat file

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    surface = ['W';'M'];
    
for h = 1:length(hemispheres(:,1))    
    
    for i = 1:length(surface(:,1))
        
        switch surface(i,:)
            case 'W'
                filename = '_finalcluster_';
                finalname = '/finalcluster_';
                atlas = '_full_3mm_int_border';
                IJK = 'IJKfromXYZ_3mm';
            case 'M'
                filename = '_finalcluster_midthickness_';
                finalname = '/finalcluster_midthickness_';
                atlas = '_full_3mm_intM_border';
                IJK = 'Midthickness_IJKfromXYZ_3mm';
        end
        
        clusterimagename = [dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) filename kmeansfile];
        clusterimage = niigzopen(clusterimagename);

        %Convert clusterimage to clusterimagemat
        node_atlas = load([dir '/FromAlex/' hemispheres(h,:) atlas]);
        IJK_atlas = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_fcMRIDay1_fDTI_iDTI_Combined/' IJK]); %Nongeneral Usage
    
        %Atlas IJK values
        testnode(:,1) = IJK_atlas.IJK(:,1);
        testnode(:,2) = IJK_atlas.IJK(:,2);
        testnode(:,3) = IJK_atlas.IJK(:,3);
    
        %Find image IJK values
        index = find(clusterimage.img>0);
        [X,Y,Z] = ind2sub(size(clusterimage.img),index);
        subs = [X Y Z]-1;
        
        %Match image and atlas IJK values
        for t = 1:length(testnode(:,1))
            distance = sqrt((testnode(t,1) - subs(:,1)).^2 + (testnode(t,2) - subs(:,2)).^2 + (testnode(t,3) - subs(:,3)).^2);            
            mindist = min(distance);
            target = find(distance==mindist);
            match(t) = target(1);
        end
    
    
        %Create mat file of image
        masks = load('/media/1TB/Connectome_Project/CommonFiles/LR_pitt_masks');
        switch hemispheres(h,:)
            case 'L'
                mask = masks.left_mask;
            case 'R'
                mask = masks.right_mask;
        end
    
        clusterimagemat.finalcluster = zeros(size(mask));
    
        for j = 1:length(match)
            clusterimagemat.finalcluster(node_atlas.node_atlas(j,2),node_atlas.node_atlas(j,1)) = clusterimage.img(index(match(j)));
        end
    
        clusterimagematname = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results finalname kmeansfile '.mat'];
        finalclusters = clusterimagemat.finalcluster;
        save(clusterimagematname, 'finalclusters');
        
        %Remake clusterimage
        newclusterimage = clusterimage;
        newclusterimage.img = zeros(size(newclusterimage.img));
        newsubs = subs(match,1:3);
        for j = 1:length(match)
            newclusterimage.img(newsubs(j,1)+1,newsubs(j,2)+1,newsubs(j,3)+1) = clusterimage.img(index(match(j)));
        end
        
        niigzsave(newclusterimage,clusterimagename);
    
    end
    
 end
 end   