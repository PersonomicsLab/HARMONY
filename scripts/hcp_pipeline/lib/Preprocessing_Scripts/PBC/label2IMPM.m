function [ output_args ] = label2IMPM(label,labelheader,MPMName,IMPMName,structure,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

gii = gifti(label);
matrix = gii.cdata;
giilabel = gii.private;
gii = gifti(labelheader);

prob = single(zeros(length(matrix),length(giilabel.label.key)-1));

All = single(zeros(size(matrix,1),size(matrix,2),length(giilabel.label.key)-1));

MPM = uint32(zeros(length(matrix),1));

for i=1:(length(giilabel.label.key)-1)
    Binary = single(zeros(size(matrix)));
    Binary(matrix == i) = 1;
    prob(:,i) = mean(Binary,2);
    All(:,:,i) = Binary;
end

prob = [prob ones(length(matrix),1)-mean(sum(All(:,:,:),3),2)];

[C I] = max(prob,[],2);

I(I==length(giilabel.label.key)) = 0;

MPM = uint32(I);

MPMgii = gii;

MPMgii.cdata = MPM;

save(MPMgii,MPMName,'GZipBase64Binary');

unix([wbcommand ' -set-map-names ' MPMName ' -map 1 MPM']);
unix([wbcommand ' -set-structure ' MPMName ' ' structure]);

MPM = uint32(zeros(size(matrix,1),size(matrix,2)));

for i=1:size(matrix,2)
    s = [1:1:size(matrix,2)];
    c=1;
    S=0;
    for j=1:size(matrix,2)
        if i==j
            two=1+1;
        else
        S(c) = s(j);
        c=c+1;
        end       
    end
    All(:,S,:);
    prob = single(zeros(length(matrix),length(giilabel.label.key)-1));
    for j=1:(length(giilabel.label.key)-1)
        prob(:,j) = mean(All(:,S,j),2);
    end
    
    prob = [prob ones(length(matrix),1)-mean(sum(All(:,S,:),3),2)];

    [C I] = max(prob,[],2);
    
    I(I==length(giilabel.label.key)) = 0;

    MPM(:,i) = uint32(I);
end

IMPM = uint32(zeros(length(matrix),1));

for i=1:(length(giilabel.label.key)-1)
    Binary = single(zeros(size(matrix)));
    Binary(MPM == i) = 1;
    prob(:,i) = mean(Binary,2);
end

[C I] = max(prob(max(prob,[],2) == 1,:),[],2);

IMPM(max(prob,[],2) == 1) = uint32(I);

IMPMgii = gii;

IMPMgii.cdata = IMPM;

save(IMPMgii,IMPMName,'GZipBase64Binary');

unix([wbcommand ' -set-map-names ' IMPMName ' -map 1 IMPM']);
unix([wbcommand ' -set-structure ' IMPMName ' ' structure]);

end

