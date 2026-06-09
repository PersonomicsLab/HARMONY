function [ output_args ] = GroupAverageGIFTITimeSeries(MatlabSTRING,CommonFiles,NameOffMRI)
MatlabSTRING = regexp(MatlabSTRING, '\ ', 'split');



for i=1:length(MatlabSTRING)
    gii = gifti(MatlabSTRING{i});
    gii = gii.cdata;
    for j=1:size(gii,2)
        MergedCellArray{i,j} = gii(:,j);
    end
end

for j=1:size(MergedCellArray,2)
    for i=1:size(MergedCellArray,1)
        Array(:,i) = MergedCellArray{i,j};
    end
    Mean(:,j) = mean(Array,2);
end

save(gifti(Mean),[CommonFiles '/' NameOffMRI '.gii'],'ExternalFileBinary') %might mess up Caret6?

end

