function [ output_args ] = CorrelateParcellation(ReferenceParcellation,ResampledParcellation,ParcellatedCorrelationsName,Header,wbcommand)
%UNTITLED5 Summary of this function goes here
%   Detailed explanation goes here
ReferenceParcellation=ciftiopen(ReferenceParcellation,wbcommand);
ResampledParcellation=ciftiopen(ResampledParcellation,wbcommand);
Header=ciftiopen(Header,wbcommand);
ParcellatedCorrelations=Header;

for i=1:size(ReferenceParcellation.cdata,2)
    ParcellatedCorrelations.cdata(i,1)=paircorr_mod(ReferenceParcellation.cdata(:,i),ResampledParcellation.cdata(:,i));
end

ParcellatedCorrelations.cdata(isnan(ParcellatedCorrelations.cdata))=0;

ciftisavereset(ParcellatedCorrelations,ParcellatedCorrelationsName,wbcommand);

end

