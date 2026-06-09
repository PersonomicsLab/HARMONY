function [ output_args ] = GroupMergeGIFTIDenseTimeSeries(MatlabSTRING,CommonFiles,NameOffMRI,numb)
MatlabSTRING = regexp(MatlabSTRING, '\ ', 'split');



for i=1:length(MatlabSTRING)
    gii = gifti(MatlabSTRING{i});
    gii = gii.cdata;
    MergedCellArray{i,1} = mean(gii,2);
    MergedCellArray{i,2} = std(gii,[],2);
    MergedCellArray{i,3} = MergedCellArray{i,2} ./ MergedCellArray{i,1};
end

for j=numb
    for i=1:size(MergedCellArray,1)
        Array(:,i) = MergedCellArray{i,j};
    end
end

save(gifti(Array),[CommonFiles '/' NameOffMRI '.gii'],'ExternalFileBinary') %might mess up Caret6?

end

