function [newfdt] = surface_select_transpose_new_batch(dir,hemispheresSTRING,results)

    %Find the voxels in tract space which are conincident with surface and
    %create inverse matrix indicating how strongly each surface voxel is
    %connected to all white matter voxels

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end

    directindirect = {'direct' 'indirect'};
    
    for h = 1:length(hemispheres(:,1))
        h
        for di = 1:length(directindirect(1,:))
            di

            surfaceresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results]; 
            coordsfile = niigzopen([surfaceresultdir '/surface_coords_for_fdt_matrix2']);

            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

            %Read in coordinates and fdt matrices

            tcoordsfile = niigzopen([resultdir '/coords_for_fdt_matrix2']);
            fdt_matrix = niigzopen([resultdir '/fdt_matrix2_' char(directindirect(1,di))]);


            coords = coordsfile.img;
            tcoords = tcoordsfile.img;

            index = zeros(1,length(coords(:,1)));

            for i = 1:length(coords(:,1))

                for n = 1:length(tcoords(:,1))

                    if coords(i,:) == tcoords(n,:)
                        index(i) = n;
                    else
                    end
                end
            end

            %Initialize new fdt matrix and coords 
            newfdt = fdt_matrix;
            newcoords = coordsfile;

            %Select surface voxels using index
            newfdt.img = fdt_matrix.img(index,:);

            %Save new fdt matrix and coords
            newfdtname = [resultdir '/orig/fdt_matrix2f_' char(directindirect(1,di))];
            newcoordsname = [resultdir '/orig/scoords_for_fdt_matrix2'];       
            newfdt.hdr.dime.dim(2) = length(newfdt.img(:,1));
            newfdt.hdr.dime.dim(3) = length(newfdt.img(1,:));
            newfdt.img = int32(newfdt.img);
            niigzsave(newfdt,newfdtname);
            niigzsave(newcoords,newcoordsname);        

            %Reinitialize new fdt matrix and coords 
            newfdt = fdt_matrix;

            %Select surface voxels using index
            newfdt.img = fdt_matrix.img(:,index);

            %Transpose matrix so that each row represents surface voxels
            %strength of connectivity to all white matter voxels
            newfdt.img = newfdt.img';

            %Save new fdt matrix and coords
            newfdtname = [resultdir '/orig/fdt_matrix2i_' char(directindirect(1,di))];
            newfdt.hdr.dime.dim(2) = length(newfdt.img(:,1));
            newfdt.hdr.dime.dim(3) = length(newfdt.img(1,:));
            newfdt.img = int32(newfdt.img);
            niigzsave(newfdt,newfdtname);
            clear newfdt fdt_matrix index
        end
    end
end
                
                