function [ output_args ] = MetricOnes(inmetric,outmetric)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

metric=gifti(inmetric);

metric.cdata = ones(size(metric.cdata));

save(metric,outmetric,'GZipBase64Binary');

end

