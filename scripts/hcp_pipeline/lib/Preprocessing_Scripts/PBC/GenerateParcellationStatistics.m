%function [ output_args ] = GenerateParcellationStatistics(pconn,areapairborderindices,outputbasename,thr,namesfile,corrthicknesstxt,myelintxt,myelinprofilestxt,myelinprofilesNames,tfMRItxt,tfMRINames,rfMRIMGTRtxt,rfMRIPartialtxt,wbcommand)
function [ output_args ] = GenerateParcellationStatistics(pconn,areapairborderindices,outputbasename,thr,namesfile,corrthicknesstxt,myelintxt,tfMRItxt,tfMRINames,rfMRIFulltxt,FeatureNames,wbcommand)

%Prepare Adjacency Matrix
adjacencypconn = ciftiopen(pconn,wbcommand);
areapairborderindices = ciftiopen(areapairborderindices,wbcommand);
adjacency = adjacencypconn.cdata;
%halfadjacency = tril(adjacency);
halfadjacency = adjacency;
%reorder = load([pconnbasename '.txt']);
fid = fopen(namesfile);
names = textscan(fid,'%s');
names = names{1,1};
%reordernames = names;
%MGTRNames = names;
FullNames = names;
%PartialNames = names;
%for i=1:length(reorder)
    %disp(['i=' num2str(i) ' reorder(i)=' num2str(reorder(i)) ' name1=' names{reorder(i),1}]);
    %reordernames{i,1} = names{reorder(i),1};
    %MGTRNames{i,1} = ['MGTR_' names{reorder(i),1}];
    %FullNames{i,1} = ['Full_' names{reorder(i),1}];
    %PartialNames{i,1} = ['Partial_' names{reorder(i),1}];
%end

%Open Feature Text Files
fid = fopen(corrthicknesstxt);
corrthicknessArray = textscan(fid,'%s');

corrthicknessArray = corrthicknessArray{1,1};

fid = fopen(myelintxt);
myelinArray = textscan(fid,'%s');

myelinArray = myelinArray{1,1};

%fid = fopen(myelinprofilestxt);
%myelinprofilesArray = textscan(fid,'%s');

%myelinprofilesArray = myelinprofilesArray{1,1};

%fid = fopen(myelinprofilesNames);
%myelinprofilesNamesArray = textscan(fid,'%s');

%myelinprofilesNamesArray = myelinprofilesNamesArray{1,1};

fid = fopen(tfMRItxt);
tfMRIArray = textscan(fid,'%s');

tfMRIArray = tfMRIArray{1,1};

fid = fopen(tfMRINames);
tfMRINamesArray = textscan(fid,'%s');

tfMRINamesArray = tfMRINamesArray{1,1};

%fid = fopen(rfMRIMGTRtxt);
%rfMRIMGTRArray = textscan(fid,'%s');

%rfMRIMGTRArray = rfMRIMGTRArray{1,1};

fid = fopen(rfMRIFulltxt);
rfMRIFullArray = textscan(fid,'%s');

rfMRIFullArray = rfMRIFullArray{1,1};


%fid = fopen(rfMRIPartialtxt);
%rfMRIPartialArray = textscan(fid,'%s');

%rfMRIPartialArray = rfMRIPartialArray{1,1};

%Generate Spreadsheet Header
%NumFeatures = 3+1+1+length(myelinprofilesNamesArray)+length(tfMRINamesArray)+length(MGTRNames)+length(PartialNames);
NumFeatures = 3+1+1+length(tfMRINamesArray)+length(FullNames);
SpreadsheetP=cell(sum(sum(halfadjacency > thr))+1,NumFeatures);
SpreadsheetT=SpreadsheetP;
SpreadsheetLCI=SpreadsheetP;
SpreadsheetUCI=SpreadsheetP;
SpreadsheetMD=SpreadsheetP;
SpreadsheetSD=SpreadsheetP;
SpreadsheetD=SpreadsheetP;
%Header={'Area1' 'Area2' 'Edges' 'corrThickness' 'MyelinMap' myelinprofilesNamesArray{:} tfMRINamesArray{:} MGTRNames{:} PartialNames{:}};
Header={'Area1' 'Area2' 'Edges' 'corrThickness' 'MyelinMap' tfMRINamesArray{:} FullNames{:}};
for i=1:length(Header)
    SpreadsheetP{1,i}=Header{1,i};
    SpreadsheetT{1,i}=Header{1,i};
    SpreadsheetLCI{1,i}=Header{1,i};
    SpreadsheetUCI{1,i}=Header{1,i};
    SpreadsheetMD{1,i}=Header{1,i};
    SpreadsheetSD{1,i}=Header{1,i};
    SpreadsheetD{1,i}=Header{1,i};
end

C={'corrThickness' 'MyelinMap' tfMRINamesArray{:} FullNames{:}}';

fileID = fopen(FeatureNames,'w');
formatSpec = '%s\n';
[nrows,ncols] = size(C);
for row = 1:nrows
    fprintf(fileID,formatSpec,C{row});
end
fclose(fileID);

%Load Data
data=single(zeros(size(halfadjacency,1),NumFeatures-3,length(corrthicknessArray)));
j=1;
for i=1:length(corrthicknessArray)
    pscalar = ciftiopen(corrthicknessArray{i,1},wbcommand);
    %reorderedsub = pscalar.cdata(reorder,:);
    %data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
    data(:,j:j+size(pscalar.cdata,2)-1,i) = pscalar.cdata;
end
%j=j+size(reorderedsub,2);
j=j+size(pscalar.cdata,2);
for i=1:length(myelinArray)
    pscalar = ciftiopen(myelinArray{i,1},wbcommand);
    %reorderedsub = pscalar.cdata(reorder,:);
    %data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
    data(:,j:j+size(pscalar.cdata,2)-1,i) = pscalar.cdata;
end
%j=j+size(reorderedsub,2);
j=j+size(pscalar.cdata,2);
%for i=1:length(myelinprofilesArray)
%    pscalar = ciftiopen(myelinprofilesArray{i,1},wbcommand);
%    reorderedsub = pscalar.cdata(reorder,:);
%    data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
%end
%j=j+size(reorderedsub,2);
for i=1:length(tfMRIArray)
    pscalar = ciftiopen(tfMRIArray{i,1},wbcommand);
    %reorderedsub = pscalar.cdata(reorder,:);
    %data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
    data(:,j:j+size(pscalar.cdata,2)-1,i) = pscalar.cdata;
end
%j=j+size(reorderedsub,2);
j=j+size(pscalar.cdata,2);
%for i=1:length(rfMRIMGTRArray)
%    pconn = ciftiopen(rfMRIMGTRArray{i,1},wbcommand);
%    reorderedsub = pconn.cdata(reorder,reorder);
%    data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
%end
%j=j+size(reorderedsub,2);
for i=1:length(rfMRIFullArray)
    pconn = ciftiopen(rfMRIFullArray{i,1},wbcommand);
    pconn.cdata(diag(diag(ones(size(pconn.cdata))))>0)=Inf; 
    %reorderedsub = pconn.cdata(reorder,reorder);
    %data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
    data(:,j:j+size(pconn.cdata,2)-1,i) = pconn.cdata;
end
%j=j+size(reorderedsub,2);
j=j+size(pconn.cdata,2);
%for i=1:length(rfMRIPartialArray)
%    pconn = ciftiopen(rfMRIPartialArray{i,1},wbcommand);
%    reorderedsub = pconn.cdata(reorder,reorder);
%    data(:,j:j+size(reorderedsub,2)-1,i) = reorderedsub;
%end
%j=j+size(reorderedsub,2);

%Run t-tests
P=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
T=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
LCI=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
UCI=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
MD=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
SD=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
D=single(zeros(size(halfadjacency,1),size(halfadjacency,2),size(data,2)));
for j=1:size(data,2)
    for I=1:size(halfadjacency,1)
        for J=1:size(halfadjacency,2)
            if halfadjacency(I,J) > thr
                %Select Values
                A=double(data(I,j,:));
                B=double(data(J,j,:));
                %Replace Missing Area NaNs with the Other Area's Value, 
                %Maximizing the Statistical Penalty
                A(isnan(A))=B(isnan(A));
                B(isnan(B))=A(isnan(B));
                %Change RSN Diagonal from Inf to NaN
                A(isinf(A))=NaN;
                B(isinf(B))=NaN;
                %if (sum(isnan(A)) + sum(isnan(B))) > 0
                %    two=1+1;
                %end
                [h p ci stats] = ttest(A,B); 
                P(I,J,j)=p;
                T(I,J,j)=stats.tstat;
                LCI(I,J,j)=ci(1);
                UCI(I,J,j)=ci(2);
                if (sum(~isnan(A)) > 0) && (sum(~isnan(B)) > 0)
                    MD(I,J,j)=mean(A(~isnan(A))-B(~isnan(B))); 
                else
                    MD(I,J,j)=NaN;
                end
                SD(I,J,j)=stats.sd;
                D(I,J,j)=MD(I,J,j)./SD(I,J,j);
            end
        end 
    end
end


dscalarP=areapairborderindices;
dscalarP.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));
dscalarT=areapairborderindices;
dscalarT.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));
dscalarLCI=areapairborderindices;
dscalarLCI.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));
dscalarUCI=areapairborderindices;
dscalarUCI.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));
dscalarMD=areapairborderindices;
dscalarMD.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));
dscalarSD=areapairborderindices;
dscalarSD.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));
dscalarD=areapairborderindices;
dscalarD.cdata=single(zeros(length(areapairborderindices.cdata),size(data,2)));

%Generate Spreadsheet
n=2;
for I=1:size(halfadjacency,1)
    for J=1:size(halfadjacency,2)
        if halfadjacency(I,J) > thr
            c=n-1;
            c
            %disp(['I=' num2str(I) ' name1=' reordernames{I,1} ' J=' num2str(J) ' name2=' reordernames{J,1} ' val=' num2str(halfadjacency(I,J)) ' n=' num2str(n)]);
            %SpreadsheetP{n,1} = reordernames{I,1};
            %SpreadsheetP{n,2} = reordernames{J,1};
            SpreadsheetP{n,1} = names{I,1};
            SpreadsheetP{n,2} = names{J,1};
            SpreadsheetP{n,3} = num2str(halfadjacency(I,J));
            SpreadsheetT{n,1} = SpreadsheetP{n,1};
            SpreadsheetT{n,2} = SpreadsheetP{n,2};
            SpreadsheetT{n,3} = SpreadsheetP{n,3};
            SpreadsheetLCI{n,1} = SpreadsheetP{n,1};
            SpreadsheetLCI{n,2} = SpreadsheetP{n,2};
            SpreadsheetLCI{n,3} = SpreadsheetP{n,3};
            SpreadsheetUCI{n,1} = SpreadsheetP{n,1};
            SpreadsheetUCI{n,2} = SpreadsheetP{n,2};
            SpreadsheetUCI{n,3} = SpreadsheetP{n,3};
            SpreadsheetMD{n,1} = SpreadsheetP{n,1};
            SpreadsheetMD{n,2} = SpreadsheetP{n,2};
            SpreadsheetMD{n,3} = SpreadsheetP{n,3};
            SpreadsheetSD{n,1} = SpreadsheetP{n,1};
            SpreadsheetSD{n,2} = SpreadsheetP{n,2};
            SpreadsheetSD{n,3} = SpreadsheetP{n,3};
            SpreadsheetD{n,1} = SpreadsheetP{n,1};
            SpreadsheetD{n,2} = SpreadsheetP{n,2};
            SpreadsheetD{n,3} = SpreadsheetP{n,3};
            for j=1:size(data,2)
                border=areapairborderindices.cdata==c;
                SpreadsheetP{n,j+3} = P(I,J,j);
                dscalarP.cdata(border,j) = log10(P(I,J,j));
                SpreadsheetT{n,j+3} = T(I,J,j);
                dscalarT.cdata(border,j) = T(I,J,j);
                SpreadsheetLCI{n,j+3} = LCI(I,J,j);
                dscalarLCI.cdata(border,j) = LCI(I,J,j);
                SpreadsheetUCI{n,j+3} = UCI(I,J,j);
                dscalarUCI.cdata(border,j) = UCI(I,J,j);
                SpreadsheetMD{n,j+3} = MD(I,J,j);
                dscalarMD.cdata(border,j) = MD(I,J,j);
                SpreadsheetSD{n,j+3} = SD(I,J,j);
                dscalarSD.cdata(border,j) = SD(I,J,j);
                SpreadsheetD{n,j+3} = D(I,J,j);
                dscalarD.cdata(border,j) = D(I,J,j);
            end
            n=n+1;
        end
    end
end

dscalarP.cdata(isinf(dscalarP.cdata))=-46;
dscalarP.cdata(isnan(dscalarP.cdata))=0;
dscalarT.cdata(isnan(dscalarT.cdata))=0;
dscalarLCI.cdata(isnan(dscalarLCI.cdata))=0;
dscalarUCI.cdata(isnan(dscalarUCI.cdata))=0;
dscalarMD.cdata(isnan(dscalarMD.cdata))=0;
dscalarSD.cdata(isnan(dscalarSD.cdata))=0;
dscalarD.cdata(isnan(dscalarD.cdata))=0;


ds = cell2dataset(SpreadsheetP);
export(ds,'file',[outputbasename '_Pstats.csv'],'delimiter',',')
ciftisavereset(dscalarP,[outputbasename '_Pstats.dscalar.nii'],wbcommand);
ds = cell2dataset(SpreadsheetT);
export(ds,'file',[outputbasename '_Tstats.csv'],'delimiter',',')
ciftisavereset(dscalarT,[outputbasename '_Tstats.dscalar.nii'],wbcommand);
ds = cell2dataset(SpreadsheetLCI);
export(ds,'file',[outputbasename '_LCIstats.csv'],'delimiter',',')
ciftisavereset(dscalarLCI,[outputbasename '_LCIstats.dscalar.nii'],wbcommand);
ds = cell2dataset(SpreadsheetUCI);
export(ds,'file',[outputbasename '_UCIstats.csv'],'delimiter',',')
ciftisavereset(dscalarUCI,[outputbasename '_UCIstats.dscalar.nii'],wbcommand);
ds = cell2dataset(SpreadsheetMD);
export(ds,'file',[outputbasename '_MDstats.csv'],'delimiter',',')
ciftisavereset(dscalarMD,[outputbasename '_MDstats.dscalar.nii'],wbcommand);
ds = cell2dataset(SpreadsheetSD);
export(ds,'file',[outputbasename '_SDstats.csv'],'delimiter',',')
ciftisavereset(dscalarSD,[outputbasename '_SDstats.dscalar.nii'],wbcommand);
ds = cell2dataset(SpreadsheetD);
export(ds,'file',[outputbasename '_Dstats.csv'],'delimiter',',')
ciftisavereset(dscalarD,[outputbasename '_Dstats.dscalar.nii'],wbcommand);

two=1+1;
end

