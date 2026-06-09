function [ GIout ] = CalculateGI(FDG,CMRO2,GI,mask,SCALE,SLOPE,INTERCEPT)
%#GI    = SCALE*FDG - (SLOPE*CMRO2 + INTERCEPT)

FDG=gifti(FDG);
CMRO2=gifti(CMRO2);
mask=gifti(mask);
mask=mask.cdata > 0;

GIout=FDG;
GIout.cdata = zeros(size(GIout.cdata));
GIout.cdata(mask) = (SCALE .* FDG.cdata(mask)) - ((SLOPE .* CMRO2.cdata(mask)) + INTERCEPT);

save(GIout,GI,'GZipBase64Binary');

end

