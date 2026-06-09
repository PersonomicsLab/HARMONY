function [ output_args ] = MakeMatrix2(inputdot,outputgii)

dot = load(inputdot);
X = spconvert(dot);
mat = single(full(X));
clear X dot
gii = gifti(mat); %Transpose?
clear mat
save(gii,outputgii,'ExternalFileBinary');
            
end

