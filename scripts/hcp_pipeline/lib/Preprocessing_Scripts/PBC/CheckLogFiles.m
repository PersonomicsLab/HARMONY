function [ output_args ] = CheckLogFiles(pconn,namesfile,LogDir,missing,found,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
adjacencypconn = ciftiopen(pconn,wbcommand);
adjacency = triu(adjacencypconn.cdata);

fid = fopen(namesfile);
names = textscan(fid,'%s');
names = names{1,1};
Header={'NumEdges' 'NameOne' 'NameTwo'};
for i=1:length(Header)
    cellmissing{1,i}=Header{1,i};
end
for i=1:length(Header)
    cellfound{1,i}=Header{1,i};
end
N=2;
n=2;
for i=1:size(adjacency,1)
    for j=1:size(adjacency,2)
        if adjacency(i,j) > 0
            i_j=0;
            j_i=0;
            %Does i then j exist?
            if exist([LogDir '/' names{i} '_' names{j} '.border'], 'file' )
                i_j=1;
                Di_j=dir([LogDir '/' names{i} '_' names{j} '.border']);
            end
            %Does j then i exist?
            if exist([LogDir '/' names{j} '_' names{i} '.border'], 'file' )
                j_i=1;
                Dj_i=dir([LogDir '/' names{j} '_' names{i} '.border']);
            end         
            %if both exist, which is newer?
            switch (i_j + j_i)
                case 1
                    if i_j==1
                        movefile([LogDir '/' names{i} '_' names{j} '.border'],[LogDir '/Done']);
                        movefile([LogDir '/' names{i} '_' names{j} '.func.gii'],[LogDir '/Done']);
                        movefile([LogDir '/' names{i} '_' names{j} '.txt'],[LogDir '/Done']);
                    end
                    if j_i==1
                        movefile([LogDir '/' names{j} '_' names{i} '.border'],[LogDir '/Done']);
                        movefile([LogDir '/' names{j} '_' names{i} '.func.gii'],[LogDir '/Done']);
                        movefile([LogDir '/' names{j} '_' names{i} '.txt'],[LogDir '/Done']);
                    end
                    cellfound{N,1}=adjacency(i,j);
                    cellfound{N,2}=names{i};
                    cellfound{N,3}=names{j};
                    N=N+1;
                case 2
                    if Di_j.datenum > Dj_i.datenum
                        movefile([LogDir '/' names{i} '_' names{j} '.border'],[LogDir '/Done']);
                        movefile([LogDir '/' names{i} '_' names{j} '.func.gii'],[LogDir '/Done']);
                        movefile([LogDir '/' names{i} '_' names{j} '.txt'],[LogDir '/Done']);
                        
                        movefile([LogDir '/' names{j} '_' names{i} '.border'],[LogDir '/Duplicate']);
                        movefile([LogDir '/' names{j} '_' names{i} '.func.gii'],[LogDir '/Duplicate']);
                        movefile([LogDir '/' names{j} '_' names{i} '.txt'],[LogDir '/Duplicate']);
                    end
                    if Dj_i.datenum > Di_j.datenum
                        movefile([LogDir '/' names{j} '_' names{i} '.border'],[LogDir '/Done']);
                        movefile([LogDir '/' names{j} '_' names{i} '.func.gii'],[LogDir '/Done']);
                        movefile([LogDir '/' names{j} '_' names{i} '.txt'],[LogDir '/Done']);
                        
                        movefile([LogDir '/' names{i} '_' names{j} '.border'],[LogDir '/Duplicate']);
                        movefile([LogDir '/' names{i} '_' names{j} '.func.gii'],[LogDir '/Duplicate']);
                        movefile([LogDir '/' names{i} '_' names{j} '.txt'],[LogDir '/Duplicate']);
                    end
                    cellfound{N,1}=adjacency(i,j);
                    cellfound{N,2}=names{i};
                    cellfound{N,3}=names{j};
                    N=N+1;
                case 0
                    cellmissing{n,1}=adjacency(i,j);
                    cellmissing{n,2}=names{i};
                    cellmissing{n,3}=names{j};
                    n=n+1;
            end
        end
    end
end

ds = cell2dataset(cellmissing);
export(ds,'file',missing,'delimiter',',')
ds = cell2dataset(cellfound);
export(ds,'file',found,'delimiter',',')

end

