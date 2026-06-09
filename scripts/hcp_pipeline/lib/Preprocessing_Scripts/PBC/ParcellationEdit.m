function [ output_args ] = ParcellationEdit(parcellations,edit,roi,badseg,output)
%Take the mode of individual parcellations and output the group average
parcellations = niigzopen(parcellations);
edit = niigzopen(edit);
roi = niigzopen(roi);
badseg = niigzopen(badseg);

parcs = reshape(parcellations.img,size(parcellations.img,1)*size(parcellations.img,2)*size(parcellations.img,3),size(parcellations.img,4));
edit = reshape(edit.img,size(edit.img,1)*size(edit.img,2)*size(edit.img,3),1);
roi = reshape(roi.img,size(roi.img,1)*size(roi.img,2)*size(roi.img,3),1);
badseg = reshape(badseg.img,size(badseg.img,1)*size(badseg.img,2)*size(badseg.img,3),1);

roi = find(roi == 1);

for i = 1:size(parcs,2)
    rroi = find(parcs(roi,i) == badseg(roi));
    parcs(roi(rroi),i) = edit(roi(rroi));
end

parcellations.img = reshape(parcs,size(parcellations.img,1),size(parcellations.img,2),size(parcellations.img,3),size(parcellations.img,4));

niigzsave(parcellations, output);

end

