function [output] = imhighthresh(img,upperthreshold)
%Set an upper threshold

upperthreshold = prctile(reshape(img,1,[]),upperthreshold);

output = img;
output(img > upperthreshold) = 0;

end

