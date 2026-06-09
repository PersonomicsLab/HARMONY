function [newfdt] = surface_select_transpose_batch_vol(dir,numfibers)

    %Find the voxels in tract space which are conincident with surface and
    %create inverse matrix indicating how strongly each surface voxel is
    %connected to all white matter voxels

    hemispheres = ['L';'R'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1/';

    for h = 1:length(hemispheres(:,1))
        
        surfaceresultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_pd/1'];
        coordsfile = niigzopen([surfaceresultdir '/coords_for_fdt_matrix2']);
        
        for m = 1:numfibers
        
            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatter_Results_volume_pd/' num2str(m)];
            
            %Read in coordinates and fdt matrices
            
            tcoordsfile = niigzopen([resultdir '/coords_for_fdt_matrix2_pretrans']);
            fdt_matrix = niigzopen([resultdir '/fdt_matrix2_pretrans']);
        
        
            coords = coordsfile.img;
            tcoords = tcoordsfile.img;
            fdt = fdt_matrix.img;
        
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
            newfdt.img = fdt(:,index);
        
            %Transpose matrix so that each row represents surface voxels
            %strength of connectivity to all white matter voxels
            newfdt.img = newfdt.img';
        
        
            %Save new fdt matrix and coords
            newfdtname = [resultdir '/fdt_matrix2'];
            newcoordsname = [resultdir '/coords_for_fdt_matrix2'];       
            newfdt.hdr.dime.dim(2) = length(newfdt.img(:,1));
            newfdt.hdr.dime.dim(3) = length(newfdt.img(1,:));
            newfdt.img = int32(newfdt.img);
            niigzsave(newfdt,newfdtname);
            niigzsave(newcoords,newcoordsname);
        
        end
    end
end
                
                