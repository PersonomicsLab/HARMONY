data = niigzopen('/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/DTI/dataup');
bvals = load('/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/DTI/bvals');
bvecs = load('/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/DTI/bvecs');


b0s = data;
b0s.img = zeros(size(data.img,1),size(data.img,2),size(data.img,3),31);
b0s.hdr.dime.dim(1,5) = 31;
count = 1;
for i=1:size(data.img,4)
    if bvals(1,i)==0
        b0s.img(:,:,:,count) = data.img(:,:,:,i);
        count = count + 1;
    else
    end
end
DWIs = data;
DWIs.img = zeros(size(data.img,1),size(data.img,2),size(data.img,3),256);
DWIs.hdr.dime.dim(1,5) = 256;
count = 1;
for i=1:size(data.img,4)
    if bvals(1,i)==2000
        DWIs.img(:,:,:,count) = data.img(:,:,:,i);
        count = count + 1;
    else
    end
end
niigzsave(b0s,'b0s');
niigzsave(DWIs,'DWIs');
