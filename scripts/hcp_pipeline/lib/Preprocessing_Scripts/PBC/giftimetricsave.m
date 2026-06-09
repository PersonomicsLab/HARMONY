function [ output_args ] = giftimetricsave(metric,outputfilename,outputcolumnname)
%Save Gifti files wrappers
    save(gifti(metric'),[outputfilename '.gii'],'GZipBase64Binary');
    unix(['mv ' outputfilename '.gii ' outputfilename '.metric']);
    unix(['caret_command -metric-set-column-name ' outputfilename '.metric 1 ' outputcolumnname]); 
end

