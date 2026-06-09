function [output] = imlowthresh(img,lowerthreshold)
%Set a lower threshold

lowerthreshold = prctile(reshape(img,1,[]),lowerthreshold);

output = img;
output(img < lowerthreshold) = 0;

end

