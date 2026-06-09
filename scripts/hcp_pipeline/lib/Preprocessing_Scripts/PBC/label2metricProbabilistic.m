function [metric] = label2metricProbabilistic(label,metricprobname,metricallname,structure,wbcommand)
%Convert a multi-subject/column label file of hard classifications to a
%metric containing probabilistic maps for each classification

giilabel = gifti(label);
matrix = giilabel.cdata;
giilabel = giilabel.private;

probmetric = gifti(single(zeros(length(matrix),1)));

All = single(zeros(size(matrix,1),size(matrix,2),length(giilabel.label.key)-1));

for i=1:(length(giilabel.label.key)-1)
    Binary = single(zeros(size(matrix)));
    Binary(matrix == i) = 1;
    column = mean(Binary,2);
    probmetric.private.data{1,i} = probmetric.private.data{1,1};
    probmetric.private.data{1,i}.data = column;
    All(:,:,i) = Binary;
end

save(probmetric,metricprobname,'GZipBase64Binary');

for i=1:(length(giilabel.label.key)-1)
    Label = char(giilabel.label.name(1,i+1));
    unix([wbcommand ' -set-map-names ' metricprobname ' -map ' num2str(i) ' ' Label]);
    unix([wbcommand ' -set-structure ' metricprobname ' ' structure]);
end

if ~strcmp(metricallname,'NONE')

    for i=1:size(matrix,2)
        allmetric = gifti(single(zeros(length(matrix),length(giilabel.label.key)-1)));
        allmetric.private.data{1,:}.data = All(:,i,:);
        Name=giilabel.data{1,i}.metadata(1, 2).value;
        Names=strsplit(Name,'_');
        Name=Names{1,1};
        save(allmetric,[Name '.' metricallname '.func.gii'],'GZipBase64Binary');
        for j=1:(length(giilabel.label.key)-1)
            Label = char(giilabel.label.name(1,j+1));
            unix([wbcommand ' -set-map-names ' Name '.' metricallname '.func.gii -map ' num2str(j) ' ' Label]);
        end
        unix([wbcommand ' -set-structure ' Name '.' metricallname '.func.gii ' structure]);
    end
end
end