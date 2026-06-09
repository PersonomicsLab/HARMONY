function [norm_eta_dti] = matlab2metric(subdir,Hemisphere,surface,caretbase,matlab,metric)
%Convert from Matlab flatmap array to metric file
%Usage: matlab2metric('subject folder','hemisphere','surface','caretbase',matlab array,'metric filename')
%Where 'hemisphere' is one of 'L' or 'R'
%And Where 'surface' is one of 'white' or 'midthickness'
%And where 'caretbase' has the form of 'Species.Subject'

    LR_masks = load('/media/1TB/Connectome_Project/CommonFiles/LR_pitt_masks');

    resultdir = [subdir '/ForFreeSurfer'];

    %Read in gradient maps
    dtigrad = matlab;

    %Normalize gradient maps
    switch Hemisphere
        case 'L'
            dtigrad(find(~logical(LR_masks.left_mask)))=0;
            meandti = mean(dtigrad(logical(LR_masks.left_mask)));
            stddti = std(dtigrad(logical(LR_masks.left_mask)));
        case 'R'
            dtigrad(find(~logical(LR_masks.right_mask)))=0;
            meandti = mean(dtigrad(logical(LR_masks.right_mask)));
            stddti = std(dtigrad(logical(LR_masks.right_mask)));
    end

    normdtigrad = (dtigrad-meandti)/stddti;

    %Output normalized gradient maps
    dtigradname = [resultdir '/' Hemisphere '_' metric '_Borders'];
    %save(dtigradname, 'normdtigrad','-v7.3');

    switch surface

        case 'white'
            atlas = load([subdir '/FromAlex/' Hemisphere '_full_3mm_int_border.mat']);

        case 'midthickness'
            atlas = load([subdir '/FromAlex/' Hemisphere '_full_3mm_intM_border.mat']);

    end

    basename = dtigradname;

    input_matrix=normdtigrad;
    node_atlas = atlas.node_atlas;
    m = length(node_atlas(:,1));

    %Begin Alex's Modified Code

    %im_max=max(max(input_matrix));
    im_min=min(min(input_matrix));
    im_thres=im_min-1;
    level='full';

    fido=fopen([basename '.border'],'w');

    fprintf(fido,'BeginHeader\n');
    fprintf(fido,'caret-version 5.5\n');
    fprintf(fido,'configuration_id FIDUCIAL\n');
    fprintf(fido,'encoding ASCII\n');
    fprintf(fido,'EndHeader\n');
    fprintf(fido,'%g\n',m);

    for k=1:m
        l=node_atlas(k,2)+1;
        j=node_atlas(k,1)+1;
        if (input_matrix(l,j)>im_thres) 
            fprintf(fido,'%g 1 %s_%s_%03.3u_Grid_%g_%g 25.000000 %6.4g 0.000000 0.000000\n',k-1,Hemisphere,level,input_matrix(l,j),j-1,l-1,input_matrix(l,j));
            fprintf(fido,'0.000000 0.000000 0.000000\n');
            fprintf(fido,'0 0 %g %g %g 0.000000\n',node_atlas(k,3),node_atlas(k,4),node_atlas(k,5));
        end
    end
    fclose(fido);
    %End Alex's Code

    unix(['caret_command -surface-border-projection ' resultdir '/' caretbase '.' Hemisphere '.' surface '.Fiducial.coord ' resultdir '/' caretbase '.' Hemisphere '.sphere.73730.topo ' basename '.border ' basename '.borderproj'])
    delete([basename '.border']);
    unix(['caret_command -surface-border-to-metric ' resultdir '/' caretbase '.' Hemisphere '.FLAT_CARTESIAN.73730.coord ' resultdir '/' caretbase '.' Hemisphere '.CUT.73730.topo ' basename '.borderproj ' resultdir '/' caretbase '.' Hemisphere '.' metric '.metric'])
    delete([basename '.borderproj']);
    unix(['caret_command -metric-smoothing ' resultdir '/' caretbase '.' Hemisphere '.FLAT_CARTESIAN.73730.coord ' resultdir '/' caretbase '.' Hemisphere '.CUT.73730.topo ' resultdir '/' caretbase '.' Hemisphere '.' metric '.metric '  resultdir '/' caretbase '.' Hemisphere '.' metric '.metric DILATE 5 1'])
end