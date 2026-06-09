function [newcoords] = build_coords_file(subdir,hemispheresSTRING,ROIDir,results)

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    for h = 1:length(hemispheres(:,1))
        maskdir = [subdir '/ForFreeSurfer/Results/' hemispheres(h,:) ROIDir '/ROI']; 
        exampleCoordsDir = [subdir '/ForFreeSurfer/Results/' hemispheres(h,:) results];
        mask = niigzopen([maskdir '/fdt_paths']);
        exampleCoords = niigzopen([exampleCoordsDir '/coords_for_fdt_matrix2']);
        count = 1;
        for z=1:size(mask.img,3)
            for y=1:size(mask.img,2)
                for x=1:size(mask.img,1)
                    if mask.img(x,y,z) > 0 
                        coords(count,:) = [x-1 y-1 z-1];
                        count = count + 1;
                    else
                    end
                end
            end
        end
        exampleCoords.img = coords;
        exampleCoords.hdr.dime.dim(1,2) = length(coords);
        newcoordsname = [exampleCoordsDir '/surface_coords_for_fdt_matrix2'];
        niigzsave(exampleCoords,newcoordsname);
        clear coords
   end
end
                
