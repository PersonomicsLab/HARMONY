function [ output_args ] = dlabel2IMPM(dlabel,dlabelheader,MPMName,IMPMName,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

cii = ciftiopen(dlabel,wbcommand);

%gii = gifti(label);
matrix = cii.cdata;
numlabels = max(max(cii.cdata));
cii = ciftiopen(dlabelheader,wbcommand);

prob = single(zeros(length(matrix),numlabels));

All = single(zeros(size(matrix,1),size(matrix,2),numlabels));

MPM = uint32(zeros(length(matrix),1));

for i=1:(numlabels)
    Binary = single(zeros(size(matrix)));
    Binary(matrix == i) = 1;
    prob(:,i) = mean(Binary,2);
    All(:,:,i) = Binary;
end

prob = [prob ones(length(matrix),1)-mean(sum(All(:,:,:),3),2)];

[C I] = max(prob,[],2);

I(I==(numlabels+1)) = 0;

MPM = uint32(I);

MPMcii = cii;

MPMcii.cdata = MPM;

ciftisave(MPMcii,MPMName,wbcommand);

unix([wbcommand ' -set-map-names ' MPMName ' -map 1 MPM']);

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
    prob = single(zeros(length(matrix),numlabels));
    for j=1:(numlabels)
        prob(:,j) = mean(All(:,S,j),2);
    end
    
    prob = [prob ones(length(matrix),1)-mean(sum(All(:,S,:),3),2)];

    [C I] = max(prob,[],2);
    
    I(I==(numlabels+1)) = 0;

    MPM(:,i) = uint32(I);
end

IMPM = uint32(zeros(length(matrix),1));

for i=1:(numlabels)
    Binary = single(zeros(size(matrix)));
    Binary(MPM == i) = 1;
    prob(:,i) = mean(Binary,2);
end

[C I] = max(prob(max(prob,[],2) == 1,:),[],2);

IMPM(max(prob,[],2) == 1) = uint32(I);

IMPMcii = cii;

IMPMcii.cdata = IMPM;

ciftisave(IMPMcii,IMPMName,wbcommand);

unix([wbcommand ' -set-map-names ' IMPMName ' -map 1 IMPM']);

end

