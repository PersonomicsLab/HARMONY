function [ output_args ] = ParcellationMode(parcellations,output)
%Take the mode of individual parcellations and output the group average
parcellations = niigzopen(parcellations);
parcellations.img = mode(parcellations.img,4);
parcellations.hdr.dime.dim(1,5) = 1;
niigzsave(parcellations, output);

end

