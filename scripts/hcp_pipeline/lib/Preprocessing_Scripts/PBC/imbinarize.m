function [ output ] = imbinarize(img)
%Binarize Image

output = zeros(size(img));
output(img > 0) = 1;


end

