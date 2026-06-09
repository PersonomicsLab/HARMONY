function [ output_args ] = MakeMatrix3(inputdot,outputgii)

dot = load(inputdot);
X = spconvert(dot);
mat = single(full(X+X'));
clear X dot
gii = gifti(mat);
clear mat
save(gii,outputgii,'ExternalFileBinary');
            
end

