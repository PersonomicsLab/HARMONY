function [ output_args ] = MakeMatrix1(inputdot,outputgii)

dot = load(inputdot);
X = spconvert(dot);
mat = single(full(X));
clear X dot
gii = gifti(mat);
clear mat
save(gii,outputgii,'ExternalFileBinary');
            
end

