function [metric] = dlabel2metricProbabilistic(dlabel,metricprobnameI,metricprobnameII,structureI,structureII,wbcommand)
%THIS IS A NASTY HACK

ciilabel = ciftiopen(dlabel,wbcommand);
matrix = ciilabel.cdata;
numlabels = max(max(ciilabel.cdata));
%giilabel = giilabel.private;

probmetric = gifti(single(zeros(length(matrix)/2,1)));

%All = single(zeros(size(matrix,1),size(matrix,2),numlabels));

for i=1:(numlabels-1)
    Binary = single(zeros(length(matrix)/2,1));
    Binary(matrix(1:length(matrix)/2,:) == i+1) = 1;
    column = mean(Binary,2);
    probmetric.private.data{1,i} = probmetric.private.data{1,1};
    probmetric.private.data{1,i}.data = column;
    %All(:,:,i) = Binary;
end

save(probmetric,metricprobnameI,'GZipBase64Binary');
unix([wbcommand ' -set-structure ' metricprobnameI ' ' structureI]);

probmetric = gifti(single(zeros(length(matrix)/2,1)));

for i=1:(numlabels-1)
    Binary = single(zeros(length(matrix)/2,1));
    Binary(matrix((length(matrix)/2)+1:end,:) == i+1) = 1;
    column = mean(Binary,2);
    probmetric.private.data{1,i} = probmetric.private.data{1,1};
    probmetric.private.data{1,i}.data = column;
    %All(:,:,i) = Binary;
end

save(probmetric,metricprobnameII,'GZipBase64Binary');
unix([wbcommand ' -set-structure ' metricprobnameII ' ' structureII]);

%for i=1:(length(giilabel.label.key)-1)
%    Label = char(giilabel.label.name(1,i+1));
%    unix([wbcommand ' -set-map-names ' metricprobname ' -map ' num2str(i) ' ' Label]);
%    unix([wbcommand ' -set-structure ' metricprobname ' ' structure]);
%end

%if ~strcmp(metricallname,'NONE')

%    for i=1:size(matrix,2)
%        allmetric = gifti(single(zeros(length(matrix),length(giilabel.label.key)-1)));
%        allmetric.private.data{1,:}.data = All(:,i,:);
%        Name=giilabel.data{1,i}.metadata(1, 2).value;
%        Names=strsplit(Name,'_');
%        Name=Names{1,1};
%        save(allmetric,[Name '.' metricallname '.func.gii'],'GZipBase64Binary');
%        for j=1:(length(giilabel.label.key)-1)
%            Label = char(giilabel.label.name(1,j+1));
%            unix([wbcommand ' -set-map-names ' Name '.' metricallname '.func.gii -map ' num2str(j) ' ' Label]);
%        end
%        unix([wbcommand ' -set-structure ' Name '.' metricallname '.func.gii ' structure]);
%    end
%end
end