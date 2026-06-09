function [IJK] = xyz2ijk_batch(dir,Subject)
%Convert from coordinates to voxel values

    hemispheres = ['L';'R'];
    %hemispheres = ['L'];
    %dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))


        atlas = load([dir '/FromAlex/' hemispheres(h,:) '_full_3mm_int_border']);

        image = niigzopen([dir '/ForFreeSurfer/' Subject '3']);

        IJKname = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd/IJKfromXYZ_3mm'];

        coord = niigzopen([dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_surface_pd/coords_for_fdt_matrix2']);

        IJKcoord = coord;

        %Get coordinate values
        X = atlas.node_atlas(:,6);
        Y = atlas.node_atlas(:,7);
        Z = atlas.node_atlas(:,8);

        %Get image origin displacement and voxel size
        Xorg = image.hdr.hist.srow_x(4);
        Yorg = image.hdr.hist.srow_y(4);
        Zorg = image.hdr.hist.srow_z(4);

        Xdim = image.hdr.dime.pixdim(2);
        Ydim = image.hdr.dime.pixdim(3);
        Zdim = image.hdr.dime.pixdim(4);

        %Generate I, J, K values

        IJK(:,1) = round((X-Xorg)/Xdim);
        IJK(:,2) = round((Y-Yorg)/Ydim);
        IJK(:,3) = round((Z-Zorg)/Zdim);

        IJK(:,4) = X;
        IJK(:,5) = Y;
        IJK(:,6) = Z;

        IJKcoord.hdr.dime.dim(2) = length(IJK(:,1));
        IJKcoord.hdr.dime.dim(3) = length(IJK(1,:));
        IJKcoord.img = int32(IJK);
        %niigzsave(IJKcoord,IJKname);

        save(IJKname,'IJK');
        clear IJK
    end
end
