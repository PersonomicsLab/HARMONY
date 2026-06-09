function [ nodevoxelcoords ] = matchvoxels2nodes(dir,hemispheresSTRING,subject,results,surfacetype)
%Takes a mask image of a surface and the surface itself and matches voxels
%to nodes
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end

    switch surfacetype
        case 'white'
            surfaceType = 'White';
        case 'midthickness'
            surfaceType = 'Midthickness';
    end
    
    for h = 1:length(hemispheres(:,1))
        Seeds = niigzopen([dir '/ForFreeSurfer/ROIs/' hemispheres(h,:) '_' surfaceType '_ROI']);
        surface = gifti([dir '/ForFreeSurfer/PALS18K/Human.' subject '.' hemispheres(h,:) '.' surfacetype '.18434.coord.gii']);
        Seedsind = find(Seeds.img>0);
        [I J K] = ind2sub(size(Seeds.img),Seedsind);
        X = (I * Seeds.hdr.dime.pixdim(2)) + Seeds.hdr.hist.srow_x(4); %Shift Present Don't Use
        Y = (J * Seeds.hdr.dime.pixdim(3)) + Seeds.hdr.hist.srow_y(4); %Shift Present Don't Use
        Z = (K * Seeds.hdr.dime.pixdim(4)) + Seeds.hdr.hist.srow_z(4); %Shift Present Don't Use

        nodes = surface.vertices;
        nodevoxelcoords = zeros(length(nodes),4);
        for i = 1:length(nodes)
            distance = sqrt((nodes(i,1) - X(:)).^2 + (nodes(i,2) - Y(:)).^2 + (nodes(i,3) - Z(:)).^2);
            mindistance = min(distance);
            index = find(distance==mindistance);
            nodevoxelcoords(i,1) = I(index);
            nodevoxelcoords(i,2) = J(index);
            nodevoxelcoords(i,3) = K(index);
            nodevoxelcoords(i,4) = index;
        end
        fcMRIold = load([dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/fcMRI_matrix2']);
        fcMRIs = zeros(length(nodevoxelcoords),length(fcMRIold.fcMRIs_mat));
        for i = 1:length(nodevoxelcoords)
            i
            fcMRIs(i,:) = fcMRIold.fcMRIs_mat(nodevoxelcoords(i,4),:);
        end
        fcMRIs_matname = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/fcMRI_matrix2_nodes'];
        clear fcMRIold
        save(fcMRIs_matname,'fcMRIs','-v7.3');
        nodevoxelcoordsname = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/fcMRI_matrix2_nodes_coords'];
        save(nodevoxelcoordsname,'nodevoxelcoords','-v7.3');
        clear fcMRIs nodevoxelcoords
    end
end

