function [output] = imsmooth(img,sigma)
%smooth a 2D image with Gaussian smoothing of a given sigma

kernelsize = 4 * sigma;

gaussiankernel = fspecial('gaussian',[kernelsize kernelsize], sigma);

output = imfilter(img, gaussiankernel, 'replicate');

end

