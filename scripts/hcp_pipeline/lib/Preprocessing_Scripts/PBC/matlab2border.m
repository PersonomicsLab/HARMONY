function [norm_eta_dti] = matlab2border(basename,node_atlas)
%Convert a coordinate matrix into borders


    %Begin Alex's Code

    fido=fopen([basename '.border'],'w');

    fprintf(fido,'BeginHeader\n');
    fprintf(fido,'caret-version 5.5\n');
    fprintf(fido,'configuration_id FIDUCIAL\n');
    fprintf(fido,'encoding ASCII\n');
    fprintf(fido,'EndHeader\n');
    fprintf(fido,'%g\n',length(node_atlas));

    for k=1:length(node_atlas);
       fprintf(fido,'%g 1 %03.3u 25.000000 %6.4g 0.000000 0.000000\n',k-1,1,1);
       fprintf(fido,'0.000000 0.000000 0.000000\n');
       fprintf(fido,'0 0 %g %g %g 0.000000\n',node_atlas(k,3),node_atlas(k,4),node_atlas(k,5));
    end
    fclose(fido);
    %End Alex's Code

end