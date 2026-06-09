function gaussfunc = gaussmaker(FWHM)

sigma = FWHM/(2*sqrt(2*(log(2))));
support = -FWHM:FWHM;
gaussfunc = exp(-(support).^2./(2*sigma^2));