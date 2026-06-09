function [ output_args ] = AFI(AFIin,AFIout,TRone,TRtwo)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

AFI = niigzopen(AFIin);

AFI_fa = AFI;

n=TRtwo/TRone;

AFITRone = single(AFI.img(:,:,:,1));
AFITRtwo = single(AFI.img(:,:,:,2));

AFIRatio = AFITRtwo ./ AFITRone;

AFI_numerator = (AFIRatio .* n) - 1;

AFI_denominator = ((AFIRatio - AFIRatio) + n) - AFIRatio;

AFI_temp = AFI_numerator ./ AFI_denominator;

AFI_fa.img = (acos(AFI_temp) * 180) ./ pi();

AFI_fa.hdr.dime.dim(5) = 1;
AFI_fa.hdr.dime.dim(1) = 3;
AFI_fa.hdr.dime.pixdim(5) = 1;


niigzsave(AFI_fa,AFIout);

end

