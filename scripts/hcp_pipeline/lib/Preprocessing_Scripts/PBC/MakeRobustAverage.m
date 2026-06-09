function [ output_args ] = MakeRobustAverage(InputFile,NumberOfSTDevs,roi,OutputFile)
%UNTITLED4 Summary of this function goes here
%   Detailed explanation goes here

metricall = gifti(InputFile);
roi = gifti(roi);

grandstdmetric = mean(std(metricall.cdata(roi.cdata > 0,:),[],2));

meanmetric = mean(metricall.cdata(roi.cdata > 0,:),2);
grandmeanmetric = mean(meanmetric);

meanmetric = mean(metricall.cdata(roi.cdata > 0,:),2);
repmeanmetric = meanmetric(:, ones(size(metricall.cdata,2),1));

output = roi;
output.cdata(roi.cdata == 0) = 0;
metricallrobust = metricall.cdata(roi.cdata > 0,:);

columnmean = mean(metricall.cdata(roi.cdata > 0,:),1);
repmatcolumnmean = columnmean(ones(size(metricall.cdata(roi.cdata > 0,:),1),1),:);

aboveoutliersmask = metricall.cdata(roi.cdata > 0,:) - repmatcolumnmean + grandmeanmetric > (grandmeanmetric + NumberOfSTDevs * grandstdmetric);
belowoutliersmask = metricall.cdata(roi.cdata > 0,:) - repmatcolumnmean + grandmeanmetric < (grandmeanmetric - NumberOfSTDevs * grandstdmetric);

repmeanmetric = repmeanmetric + repmatcolumnmean - grandmeanmetric;

aboveoutliers = repmeanmetric(aboveoutliersmask);
belowoutliers = repmeanmetric(belowoutliersmask);

metricallrobust(aboveoutliersmask) = aboveoutliers;
metricallrobust(belowoutliersmask) = belowoutliers;

output.cdata(roi.cdata > 0) = mean(metricallrobust,2);

save(output,OutputFile);

end

