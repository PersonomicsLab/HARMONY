function [fdt_matrix] = recombine_fdt_new_batch(dir,hemispheresSTRING,results)
%Create image of path distribution for all voxels in seed mask

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    matricies = ['f';'i'];

    directindirect = {'direct' 'indirect'};

    for h = 1:length(hemispheres(:,1))
        h
        for di = 1:length(directindirect(1,:))
            di

            %Read in fdt_matrix2, coords and tract_space_coords_for_fdt_matrix2
            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
            tract_coords = niigzopen([resultdir '/tract_space_coords_for_fdt_matrix2']);


            Xtract = tract_coords.img(:,1);
            Ytract = tract_coords.img(:,2);
            Ztract = tract_coords.img(:,3);

            numtractvoxels = length(Xtract);

            for m = 1:length(matricies(:,1))
                m
                fdt_matrix = niigzopen([resultdir '/fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))]);
                coords = niigzopen([resultdir '/scoords_for_fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))]);
                inputdir= [resultdir '/SmoothedVoxels2' matricies(m,:) '_' char(directindirect(1,di))];

                %Get coordinates from surface
                X = coords.img(:,1);
                Y = coords.img(:,2);
                Z = coords.img(:,3);
                numseedvoxels = length(X);

                newfdt = zeros(size(fdt_matrix.img));    

                for i = 1:numseedvoxels

                    voximage = niigzopen([inputdir '/Voxel' num2str(i) '__' num2str(X(i)) '_' num2str(Y(i)) '_' num2str(Z(i))]);
                    voximg = voximage.img;

                    for j = 1:numtractvoxels

                        newfdt(i,j) = voximg(Xtract(j)+1,Ytract(j)+1,Ztract(j)+1);

                    end

                    clear voximage voximg

                end        

                fdt_matrix.img = newfdt;
                smoothfdtname = [resultdir '/sfdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))];
                niigzsave(fdt_matrix,smoothfdtname)
                clear newfdt
            end
        end
    end
end
