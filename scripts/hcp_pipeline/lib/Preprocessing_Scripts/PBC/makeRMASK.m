function [newmask] = makeRMASK(mask)

% this function makes equivalent masks without matching gap sizes

d=size(mask);
gaps=nnz(~mask);

newmask=ones(d);
i=0;
while i<gaps
    randfr=ceil(rand*d(1));
    if newmask(randfr,1)==1
        newmask(randfr,1)=0;
        i=i+1;
    end
end