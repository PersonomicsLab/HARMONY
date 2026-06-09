function [ GIout ] = ReCalculateGI(FDG,CMRO2,GI,mask,SCALE,RegressionParams)
%#GI    = SCALE*FDG - (SLOPE*CMRO2 + INTERCEPT)

FDG=gifti(FDG);
CMRO2=gifti(CMRO2);
mask=gifti(mask);
mask=mask.cdata > 0;

p = polyfit(CMRO2.cdata(mask),SCALE .* FDG.cdata(mask),1);
%p = polyfit(FDG.cdata,CMRO2.cdata,1);
SLOPE = p(1,1);
INTERCEPT = p(1,2);

%SCALE = 1000 ./ mean(FDG.cdata);
%SCALE = 1;

GIout=FDG;
GIout.cdata = zeros(size(GIout.cdata));
GIout.cdata(mask) = (SCALE .* FDG.cdata(mask)) - ((SLOPE .* CMRO2.cdata(mask)) + INTERCEPT);

save(GIout,GI,'GZipBase64Binary');

unix(['echo ' num2str(SCALE) ' ' num2str(SLOPE) ' ' num2str(INTERCEPT) ' > ' RegressionParams]);

end

