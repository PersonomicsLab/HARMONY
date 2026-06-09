function [ output_args ] = fixwmhypo(wmhypo,aseg,asegnoCC)
%Take the mode of individual parcellations and output the group average

asegvol = MRIread(aseg,0);
asegnoCCvol = MRIread(asegnoCC,0);

Index = find(asegnoCCvol.vol == wmhypo);
while ~isempty(Index)
    [asegvol.vol asegnoCCvol.vol] = Dilate(Index,asegvol.vol,asegnoCCvol.vol);
    Index = find(asegnoCCvol.vol == wmhypo);
end

MRIwrite(asegvol,aseg);
MRIwrite(asegnoCCvol,asegnoCC);

end

function [VolOne VolTwo] = Dilate(Index,VolOne,VolTwo) 

[I J K] = ind2sub(size(VolOne),Index);
for i =1:length(Index)
    VolOne(Index(i)) = mode([VolOne(I(i)-1,J(i),K(i)) VolOne(I(i),J(i)-1,K(i)) VolOne(I(i),J(i),K(i)-1) VolOne(I(i)+1,J(i),K(i)) VolOne(I(i),J(i)+1,K(i)) VolOne(I(i),J(i),K(i)+1)]);
    VolTwo(Index(i)) = mode([VolTwo(I(i)-1,J(i),K(i)) VolTwo(I(i),J(i)-1,K(i)) VolTwo(I(i),J(i),K(i)-1) VolTwo(I(i)+1,J(i),K(i)) VolTwo(I(i),J(i)+1,K(i)) VolTwo(I(i),J(i),K(i)+1)]);   
end
end
