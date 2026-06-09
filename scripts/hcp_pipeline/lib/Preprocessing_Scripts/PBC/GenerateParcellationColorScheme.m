function [ output_args ] = GenerateParcellationColorScheme(StudyFolder,Subject,LowResMesh,Hemisphere,Parcellation,wbcommand,ColorsFile,ColorName,KeyAreas,ptseries,GitRepo)

ptseries = ciftiopen(ptseries,wbcommand);
ptseries.cdata = demean(ptseries.cdata,2); %I think this is the same as nets_load with the demean along dimension 1 of a transposed matrix
Colors = load(ColorsFile);

%MGT=mean(ptseries.cdata',2); ptseries.cdata=(ptseries.cdata'- (MGT * (pinv(MGT)*ptseries.cdata')))'; %MGTR makes things worse in a multiple regression

keys = textscan(KeyAreas,'%s','delimiter','@');
Colors = Colors(1:length(keys{1,1}),1:3);
keytseries=single(zeros(length(keys{1,1}),length(ptseries.cdata)));
for i=1:length(keys{1,1})
    key=keys{1,1}{i,1};
    subkeys=textscan(key,'%s','delimiter','+');
    subkeytseries=single(zeros(length(subkeys{1,1}),length(ptseries.cdata)));
    for j=1:length(subkeys{1,1})
        subkey=str2num(subkeys{1,1}{j,1});
        subkeytseries(j,:)=ptseries.cdata(subkey,:);
    end
    if size(subkeytseries,1) > 1
      keytseries(i,:)=mean(subkeytseries);
    else
      keytseries(i,:)=subkeytseries;
    end
end
%r=corrcoef([keytseries' ptseries.cdata']);
%r=r(size(keytseries,1)+1:end,1:size(keytseries,1));
r=(pinv(demean(keytseries'))*ptseries.cdata')';
rthr=r;
%rthr(r<0)=0;
for i=1:length(keys{1,1})
    %rthr(:,i)=rthr(:,i)./max(rthr(:,i));
    rthr(:,i) = (rthr(:,i)-min(rthr(:,i))) ./ (max(rthr(:,i)-min(rthr(:,i))));
end

colors = rthr * Colors;

rcolors=colors;
for i=1:size(colors,2)
    %rcolors(:,i)=(colors(:,i)./max(colors(:,i)));
    rcolors(:,i)=(colors(:,i)-min(colors(:,i)))./max((colors(:,i)-min(colors(:,i))));
end

% for i=1:length(rcolors)
%     rcolors(i,:)=rgb2hsv(rcolors(i,:));
%     rcolors(i,3)=1;
%     rcolors(i,2)=1;
%     rcolors(i,:)=round(hsv2rgb(rcolors(i,:))*255);
% end

rcolors=rgb2hsv(rcolors);
%rcolors(:,3)=1;
%rcolors(:,2)=1;
rcolors=round(hsv2rgb(rcolors)*255);

rcolors(:,4) = 255;

dlmwrite([StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp.txt'],rcolors,' ');
unix([GitRepo '/RecolorHemisphericParcellation.sh ' StudyFolder ' ' Subject ' ' Hemisphere ' ' LowResMesh ' ' Parcellation ' ' wbcommand ' ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp.txt ' ColorName]);    
unix(['rm ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp.txt']);
end

