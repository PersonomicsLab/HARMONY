function [ output_args ] = ParcellationNotes(basename,outdir,pthresh,dthresh,FeatureMask)

%StudyFolder='/media/myelin/brainmappers/Connectome_Project/HCP_PhaseTwo';
%GroupAverageName='Q1-Q6_RelatedParcellation210';
%LowResMesh='32';
%Parcellation='L.CorticalAreas_dil';
%Parcellation='R.CorticalAreas_dil';
%pthresh=0.05;
%dthresh=1;

starvector=[1 2 3 4 5];
countlimit=5;

%if exist(outdir)
%    unix(['rm -r ' outdir]);
%    mkdir(outdir)
%else
%    mkdir(outdir)
%end    
fid = fopen([basename '_Pstats.csv']);
SpreadSheetP=textscan(fid,'%s','delimiter',',');
fid = fopen([basename '_Dstats.csv']);
SpreadSheetD=textscan(fid,'%s','delimiter',',');
%FeatureMask=[0 0 0 1 2 0 0 0 0 0 0 0 0 0 0 0 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4];
%FeatureMask=[0 0 0 1 2 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4 4];
FeatureMask=load(FeatureMask);
FeatureMask=[0 0 0 FeatureMask];
SpreadSheetP = reshape(SpreadSheetP{1,1},length(FeatureMask),length(SpreadSheetP{1,1})/length(FeatureMask))';
SpreadSheetD = reshape(SpreadSheetD{1,1},length(FeatureMask),length(SpreadSheetD{1,1})/length(FeatureMask))';

SortedSpreadSheetP=SpreadSheetP;
SortedSpreadSheetD=SpreadSheetD;
SortSpreadSheet=single(zeros(size(SpreadSheetD,1),size(SpreadSheetD,2)));
for i=2:size(SpreadSheetP,1)
    for k=3:max(FeatureMask)
        [junk I]=sort(abs(single(str2double(SpreadSheetD(i,FeatureMask==k)))),'descend');
        P=SpreadSheetP(i,FeatureMask==k);
        SortedSpreadSheetP(i,FeatureMask==k)=P(I);
        D=SpreadSheetD(i,FeatureMask==k);
        SortedSpreadSheetD(i,FeatureMask==k)=D(I);
        loc=find(FeatureMask==k);
        SortSpreadSheet(i,FeatureMask==k) = I+loc(1)-1;
    end
end
Header={'Area' 'Edges' 'Thick' 'Myelin' 'tfMRI' 'rfMRI'}; %%%

pthresh=pthresh/(sum(FeatureMask > 0)*((size(SpreadSheetP,1)-1))); %don't divide by 2 because 2 tailed and 2x the tests because both directions are tested
disp(['Bonferroni p=' num2str(pthresh)]);
clear DISP
Area='';
Same=0;
n=0;
l=0;
DArray=zeros(size(SpreadSheetP,1),length(FeatureMask));
PArray=ones(size(SpreadSheetD,1),length(FeatureMask));
DArrayTest=zeros(size(SpreadSheetP,1),length(FeatureMask));
PArrayTest=ones(size(SpreadSheetD,1),length(FeatureMask));
for i=2:size(SpreadSheetP,1)
    if strcmp(Area,SpreadSheetP{i,1})
        Same=1;
        l=l+1;
    else
        Same=0;
        if ~l==0
            %Remember there is a copy of this at the end%
            Title={Area Area Area Area Area Area}; %%%
            [junk I]=sort(single(str2double(DISP(:,2))),'descend');
            DISP=DISP(I,:);
            DISP=[Title ; Header ; DISP];
            disp(DISP);
            ds = cell2dataset(DISP);
            export(ds,'file',[outdir '/' Area '.txt'],'delimiter','\t')
            clear DISP
            %/End Remember there is a copy of this at the end%
        end
        l=1;
        n=n+1;
    end
    Area=SpreadSheetP{i,1};
    for k=1:max(FeatureMask)+2
        DISP{l,k}='';
    end
    DISP{l,1}=SpreadSheetP{i,2};
    DISP{l,2}=SpreadSheetP{i,3};
    k=3;
    DISP{l,k}='-';
    c=[0 0 0 0 0 0]; %%%
    for j=1:size(SpreadSheetP,2)
        if FeatureMask(j) > 0 
            k=FeatureMask(j)+2;
            DArray(i,j)=str2num(SortedSpreadSheetD{i,j});
            PArray(i,j)=str2num(SortedSpreadSheetP{i,j});
            DArrayTest(i,j)=(abs(str2num(SortedSpreadSheetD{i,j})) > dthresh);
            PArrayTest(i,j)=(str2num(SortedSpreadSheetP{i,j}) < pthresh);
            if (str2num(SortedSpreadSheetP{i,j}) < pthresh) && (abs(str2num(SortedSpreadSheetD{i,j})) > dthresh)
                STAR='';
                for m=1:length(starvector)
                    if abs(str2num(SortedSpreadSheetD{i,j})) > starvector(m)
                        STAR=[STAR '*'];
                    end
                end
                c(k)=c(k)+1;
                if (strcmp(Header{1,k},'tfMRI') || strcmp(Header{1,k},'rfMRI')) && c(k) <= countlimit  %%%
                    NAME = SpreadSheetP{1,SortSpreadSheet(i,j)};
                elseif strcmp(Header{1,k},'tfMRI') || strcmp(Header{1,k},'rfMRI')
                    NAME = '';
                    STAR = '';
                else
                    NAME = '';
                end
                if strcmp(DISP{l,k},'-') || strcmp(DISP{l,k},'+')
                    DISP{l,k}=[STAR NAME];
                else 
                    DISP{l,k}=[DISP{l,k} STAR NAME];
                end
            elseif (str2num(SortedSpreadSheetP{i,j}) < pthresh)
                if strcmp(DISP{l,k},'+') 
                    DISP{l,k}=DISP{l,k};
                elseif strcmp(DISP{l,k},'') || strcmp(DISP{l,k},'-')
                    DISP{l,k}='+';
                else
                    DISP{l,k}=DISP{l,k};
                end                
            else
                if strcmp(DISP{l,k},'-') || strcmp(DISP{l,k},'+')
                    DISP{l,k}=DISP{l,k};
                elseif strcmp(DISP{l,k},'') 
                    DISP{l,k}='-';
                else
                    DISP{l,k}=DISP{l,k};
                end
            end
        end
    end
    for k=5:6 %%%
        if c(k) > countlimit
            DISP{l,k}=[DISP{l,k} '+' num2str(c(k)) 'others'];
        end
    end
end

Title={Area Area Area Area Area Area}; %%%
[junk I]=sort(single(str2double(DISP(:,2))),'descend');
DISP=DISP(I,:);
DISP=[Title ; Header ; DISP];
disp(DISP);
ds = cell2dataset(DISP);
export(ds,'file',[outdir '/' Area '.txt'],'delimiter','\t')
clear DISP
ArrayTest=DArrayTest(2:end,:).*PArrayTest(2:end,:);
Thickness=ArrayTest(:,FeatureMask==1);
Myelin=ArrayTest(:,FeatureMask==2);
Task=sum(ArrayTest(:,FeatureMask==3),2)>0;
Rest=sum(ArrayTest(:,FeatureMask==4),2)>0;
NumCategories=Myelin+Thickness+Task+Rest;

pArrayTest=PArrayTest(2:end,:);
pThickness=pArrayTest(:,FeatureMask==1);
pMyelin=pArrayTest(:,FeatureMask==2);
pTask=sum(pArrayTest(:,FeatureMask==3),2)>0;
pRest=sum(pArrayTest(:,FeatureMask==4),2)>0;
pNumCategories=pMyelin+pThickness+pTask+pRest;

save([outdir '/matlabout.mat'],'pNumCategories','NumCategories','PArray','FeatureMask','DArray','pthresh');
unix(['echo "' num2str(log10(pthresh)) '" > ' outdir '/pthresh.txt']); 

%figure; hist(NumCategories,[0 1 2 3 4]);
%PArray=PArray(2:end,FeatureMask>0);
%figure; hist(log10(PArray(:)),100);
%DArray=DArray(2:end,FeatureMask>0);
%figure; hist(abs(DArray(:)),100);
%mean(mean(PArray(~isnan(PArray(2:end,4:end)))<pthresh))
%mean(mean(PArray(~isnan(PArray(2:end,4:end)))==0))
%mean(mean(abs(DArray(~isnan(DArray(2:end,4:end))))>1))
two=1+1;
end
