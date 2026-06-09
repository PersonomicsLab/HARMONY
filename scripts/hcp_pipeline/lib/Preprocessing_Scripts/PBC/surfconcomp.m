function [idx,comp] = surfconcomp(vf,x,minsize)
% idx = surfconcomp(vf,x,[minsize])
% vf is a gifti surface (needs to have faces and vertices)
% x is a Nx1 surface map
% idx = connected components (ordered by size)
%
% S.Jbabdi 05/11
if(nargin<3)
    minsize=0;
end
if(isempty(find(x,1)))
    idx=zeros(size(x));
    comp=[];
    return;
end

v=double(vf.vertices);
f=double(vf.faces);

N=size(v,1);

% get CIJ matrix
idx=f.*(ismember(f,find(x)));
idx=[idx(:,[1 2]);idx(:,[1 3]);idx(:,[3 2])];
idx=idx(~~prod(idx,2),:);
CIJ = sparse(idx(:,1),idx(:,2),ones(size(idx,1),1),N,N);
nzx = find(x);
comp={nzx(1)};
siz =1;
while(~isempty(nzx))
    r=nzx(1);
    c=find(CIJ(r,:));
    g=unique([r;c(:)]);
    nzx=setdiff(nzx,g);
    
    foundcomp=false;
    for j=1:length(comp)
        if(sum(ismember(comp{j},g)))
            comp{j}=union(comp{j},g);
            siz(j)=length(comp{j});
            foundcomp=true;
            break;
        end
    end
    if(~foundcomp)
        comp=[comp g];
        siz=[siz;length(comp{end})];
    end
end

% merge components
comp = fix_comp(comp);
siz=zeros(length(comp),1);
for i=1:length(comp)
    siz(i)=length(comp{i});
end

[~,ind]=sort(siz,'descend');
comp=comp(ind);

disp(['Connected Components : ' num2str(length(comp))]);
disp([' Largest Component   : ' num2str(length(comp{1}))]);

idx=zeros(N,1);
for i=1:length(comp)
    if(length(comp{i})>=minsize)
        idx(comp{i})=i;
    end
end



function comp = fix_comp(comp)
% merge components
for i=1:length(comp)-1 
    for j=i+1:length(comp)
        if(~isempty(intersect(comp{i},comp{j})))
            comp{i}=union(comp{i},comp{j});
            comp=comp(setdiff(1:length(comp),j));
            comp=fix_comp(comp);
            return;
        end
        
    end
end





