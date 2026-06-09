function [ dataout ] = PartialVolumeCorrection(data,smoothedmaskouter,smoothedmaskinner,mask,output)
%Partial Volume Correction of Data

data = gifti(data);

smoothedmaskouter = gifti(smoothedmaskouter);

smoothedmaskinner = gifti(smoothedmaskinner);

mask = gifti(mask);

mask = mask.cdata > 0;

dataout = data;

dataout.cdata = zeros(size(dataout.cdata));

datamean = mean(data.cdata(mask));

dataout.cdata(mask) = ((data.cdata(mask)-datamean) - ([smoothedmaskouter.cdata(mask)-mean(smoothedmaskouter.cdata(mask)) smoothedmaskinner.cdata(mask)-mean(smoothedmaskinner.cdata(mask))] * (pinv([smoothedmaskouter.cdata(mask)-mean(smoothedmaskouter.cdata(mask)) smoothedmaskinner.cdata(mask)-mean(smoothedmaskinner.cdata(mask))])*(data.cdata(mask)-datamean)))) + datamean;

%dataout.cdata(mask) = data.cdata(mask) ./ smoothedmaskinner.cdata(mask);

save(dataout,output,'GZipBase64Binary');
end

