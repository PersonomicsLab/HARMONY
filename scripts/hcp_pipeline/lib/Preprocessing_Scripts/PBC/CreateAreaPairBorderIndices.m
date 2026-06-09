function [ output_args ] = CreateAreaPairBorderIndices(adjacency,origrois,dilrois,erorois,indicesoutname,thr,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

adjacency=ciftiopen(adjacency,wbcommand);
adjacency=adjacency.cdata;
origrois=ciftiopen(origrois,wbcommand);
dilrois=ciftiopen(dilrois,wbcommand);
erorois=ciftiopen(erorois,wbcommand);

erorois=max(erorois.cdata,[],2);

indicesout=origrois;
indicesout.cdata=single(zeros(length(indicesout.cdata),1));

c=2;
for i=1:size(adjacency,1)
    for j=1:size(adjacency,2)
        if adjacency(i,j) > thr
            roi=dilrois.cdata(:,i).*dilrois.cdata(:,j).*origrois.cdata(:,i);
            indicesout.cdata(roi>0,1)=c;
            c=c+1;
        end
    end        
end

indicesout.cdata(erorois>0,1)=1;

ciftisavereset(indicesout,indicesoutname,wbcommand);

end

