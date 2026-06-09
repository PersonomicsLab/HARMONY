function [newfdt,newcoords] = emptyfdt_remover_new_batch(dir,hemispheresSTRING,results)

    %Find the voxels in fdt_matrix which have no path distribution values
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
       
            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

            %Read in coordinates and fdt matrices
            coords = niigzopen([resultdir '/orig/scoords_for_fdt_matrix2']);

            for m = 1:length(matricies(:,1))
                m
                fdt_matrix = niigzopen([resultdir '/orig/fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))]);

                newfdt = fdt_matrix;
                newcoords = coords;
                count = 1;

                %Find empty path distributions and build new matrix without them

                index = 0;
                for i = 1:length(fdt_matrix.img(:,1))


                    empty = find(fdt_matrix.img(i,:)>0);
                    if isempty(empty)
                        index(count) = i;
                        count = count + 1
                    else
                    end
                end

                if index(:) == 0
                    count = 0
                else
                    newfdt.img(index,:) = [];
                    newcoords.img(index,:) = [];
                end

                %Save new matrix and coordinates
                newfdt.hdr.dime.dim(2) = length(newfdt.img(:,1));
                newfdt.hdr.dime.dim(3) = length(newfdt.img(1,:));
                newcoords.hdr.dime.dim(2) = length(newcoords.img(:,1));
                newfdtname = [resultdir '/fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))];
                newcoordsname = [resultdir '/scoords_for_fdt_matrix2' matricies(m,:) '_' char(directindirect(1,di))];
                niigzsave(newfdt, newfdtname)
                niigzsave(newcoords, newcoordsname)
                clear index count empty
            end
        end
    end
end

