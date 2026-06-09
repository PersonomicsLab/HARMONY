function [ output_args ] = GroupMergeGIFTITimeSeries(MatlabSTRING,CommonFiles,NameOffMRI,numb)
MatlabSTRING = regexp(MatlabSTRING, '\ ', 'split');



for i=1:length(MatlabSTRING)
    gii = gifti(MatlabSTRING{i});
    gii = gii.cdata;
    for j=1:size(gii,2)
        MergedCellArray{i,j} = gii(:,j);
    end
end


for j=numb
    for i=1:size(MergedCellArray,1)
        Array(:,i) = MergedCellArray{i,j};
    end
end

save(gifti(Array),[CommonFiles '/' NameOffMRI '.gii'],'ExternalFileBinary') %might mess up Caret6?

end

