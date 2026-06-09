function [fcMRI] = recombine_fcMRI_batch(dir)
%Create image of path distribution for all voxels in seed mask

    hemispheres = ['L';'R'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject3/';
    
    for h = 1:length(hemispheres(:,1))
    %for h = 2:length(hemispheres(:,1))

        h
        %Read in fdt_matrix2, coords and tract_space_coords_for_fdt_matrix2
        inputdir = [dir '/ForFreeSurfer/Results/fcMRI_Results/FromAlex/' hemispheres(h,:)];
        resultdir = [dir '/ForFreeSurfer/Results/fcMRI_Results'];
        IJK = load([dir '/FromAlex/' hemispheres(h,:) '_M_IJKfromXYZ_3mm.mat']);
        fcMRI_Mask = niigzopen([dir '/ForFreeSurfer/Results/fcMRI_Results/FromAlex/glm_atlas_mask_333']);
        %coords = niigzopen([resultdir '/coords_for_fdt_matrix2']);
        %tract_coords = niigzopen([resultdir '/tract_space_coords_for_fdt_matrix2']);
        %fdt_matrix = niigzopen([resultdir '/fdt_matrix2']);
        
        %smoothfdt = fdt_matrix;
        %newfdt = zeros(size(fdt_matrix.img));    
        
        %Get coordinates from surface
        X = IJK.IJK(:,1);
        Y = IJK.IJK(:,2);
        Z = IJK.IJK(:,3);
        coords = [ X Y Z ];
           
        numseedvoxels = length(IJK.IJK);

        tract_coords = zeros(length(find(fcMRI_Mask.img==1)),3);
        k = 1;
        for z = 1:size(fcMRI_Mask.img,3);
            for y = 1:size(fcMRI_Mask.img,2);
                for x = 1:size(fcMRI_Mask.img,1);
                    if fcMRI_Mask.img(x,y,z)==1
                        tract_coords(k,:)= [ x-1 y-1 z-1 ];
                        k = k + 1;
                    end
                end
            end
        end
        
        Xtract = tract_coords(:,1);
        Ytract = tract_coords(:,2);
        Ztract = tract_coords(:,3);

            
        numtractvoxels = length(Xtract);
        
        fcMRI = zeros(numseedvoxels,numtractvoxels);
        for i = 1:numseedvoxels
        %for i = 3954
            i
            if exist([inputdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i)) '.nii.gz'])>0;
                voximage = niigzopen([inputdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i))]);
                voximg = voximage.img;
            else
                for n=1:length(IJK.IJK(:,1))
                    if IJK.IJK(n,1:3)==[X(i) Y(i) Z(i)]
                        if exist([inputdir '/Voxel' num2str(n) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i)) '.nii.gz'])>0;
                            voximage = niigzopen([inputdir '/Voxel' num2str(n) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i))]);
                            voximg = voximage.img;
                            break
                        else
                        end
                    else
                    end
                end
            end
            %voximg = load([inputdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i)) '.4dfp.img']);
            %fname = [inputdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i)) '.4dfp.img'];
            %fidm = fopen(fname,'r','ieee-be');
            %voximg = single(fread(fidm,'float'));
            %fclose(fidm);
            
            for j = 1:numtractvoxels
                
                fcMRI(i,j) = voximg(Xtract(j)+1,Ytract(j)+1,Ztract(j)+1);
            
            end
            
            clear voximage voximg
        
        end
        
        
        %smoothfdt.img = newfdt;
        fcMRIname = [resultdir '/' hemispheres(h,:) '_fcMRI_matrix2'];
        tractspacename = [resultdir '/' hemispheres(h,:) '_tract_space_coords_for_fcMRI_matrix2'];
        coordsname = [resultdir '/' hemispheres(h,:) '_coords_for_fcMRI_matrix2'];
        Maskname = [resultdir '/' hemispheres(h,:) '_lookup_tractspace_fcMRI_matrix2'];
        save(fcMRIname,'fcMRI','-v7.3');
        save(tractspacename, 'tract_coords','-v7.3');
        save(coordsname, 'coords','-v7.3');
        niigzsave(fcMRI_Mask,Maskname);
    end
end
