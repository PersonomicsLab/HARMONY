function [ output_args ] = LabelAverageCIFTIdtseries(dtseries,labelleft,maskleft,labelright,maskright,ciftiout,csvname,csvout)
%LabelAverageCIFTIdtseries(dtseries,labelleft,maskleft,labelright,maskright,ciftiout,masklabelleftout,masklabelrightout)
cifti = ciftiopen(dtseries,'wb_command');

labelleft = gifti(labelleft);
labelright = gifti(labelright);

maskleft = gifti(maskleft);
maskright = gifti(maskright);

masklabelleft = labelleft;
masklabelright = labelright;

%{
masklabelleft.cdata = uint32(zeros(size(masklabelleft.cdata)));
masklabelright.cdata = uint32(zeros(size(masklabelright.cdata)));

masklabelleft.cdata(maskleft.cdata > 0) = labelleft.cdata(maskleft.cdata > 0);
masklabelright.cdata(maskright.cdata > 0) = labelright.cdata(maskright.cdata > 0);

save(masklabelleft,masklabelleftout,'GZipBase64Binary');
save(masklabelright,masklabelrightout,'GZipBase64Binary');
%}
%%{
label = [labelleft.cdata(maskleft.cdata > 0) ; labelright.cdata(maskright.cdata > 0)];

labels = unique(label)

ciftinew = cifti;

meanvals = [csvname];
percentiles = [csvname];

for i=1:length(labels)
    roi = label == labels(i);
    meanval = mean(cifti.cdata(roi));
    ciftinew.cdata(roi) = meanval;
    if meanval > 0
        data = ciftinew.cdata(ciftinew.cdata > 0);
        percentile = tiedrank(([meanval data'])') ./ length(data);
        percentile = round(percentile(1) * 100);
    elseif meanval < 0 
        data = ciftinew.cdata(ciftinew.cdata < 0);
        percentile = tiedrank(([meanval data'])') ./ length(data);
        percentile = round((percentile(1) * 100)-100);
    elseif meanval == 0
        percentile = 0;
    end
    meanvals = [meanvals ',' num2str(meanval)];
    percentiles = [percentiles ',' num2str(percentile)];
end

ciftisave(ciftinew,ciftiout,'wb_command');
%unix(['echo ' meanvals ' >> ' csvout]);
unix(['echo ' percentiles ' >> ' csvout]);

%%}

end

