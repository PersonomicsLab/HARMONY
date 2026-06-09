function [IJK] = xyz2ijk_new_batch_mid(dir,Subject,hemispheresSTRING,results)
%Convert from coordinates to voxel values

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    for h = 1:length(hemispheres(:,1))


        atlas = load([dir '/FromAlex/' hemispheres(h,:) '_full_3mm_intM_border']);

        image = niigzopen([dir '/ForFreeSurfer/' Subject '3']);

        IJKname = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results '/Midthickness_IJKfromXYZ_3mm'];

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

        %IJKcoord.hdr.dime.dim(2) = length(IJK(:,1));
        %IJKcoord.hdr.dime.dim(3) = length(IJK(1,:));
        %IJKcoord.img = int32(IJK);
        %niigzsave(IJKcoord,IJKname);

        save(IJKname,'IJK');
        clear IJK
    end
end
