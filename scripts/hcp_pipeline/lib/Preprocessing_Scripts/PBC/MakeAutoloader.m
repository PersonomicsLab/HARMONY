function [] = MakeAutoloader(matrix,outputfolder,namesuffix)
%Generate a folder with metric files from a connectivity array

if matlabpool('size') == 0  
    matlabpool open
end

if not(exist(outputfolder,'dir'))
    mkdir(outputfolder);
else
    unix(['rm -r ' outputfolder]);
    mkdir(outputfolder);
end

if not(exist([outputfolder 'T'],'dir'))
    mkdir([outputfolder 'T']);
else
    unix(['rm -r ' outputfolder 'T']);
    mkdir([outputfolder 'T']);
end

matrixT = matrix';

parfor i = 1:length(matrix)
    metric = matrix(i,:);
    giftimetricsave(gifti(metric),[outputfolder '/' zeropadstring(i-1,5) '_' namesuffix],zeropadstring(i-1,5));
    metricT = matrixT(i,:);
    giftimetricsave(gifti(metricT),[outputfolder 'T/' zeropadstring(i-1,5) '_' namesuffix],zeropadstring(i-1,5));
end

%matrix = matrix';

%parfor i = 1:length(matrix)
%    metric = matrix(i,:);
%    giftimetricsave(gifti(metric),[outputfolder 'T/' zeropadstring(i-1,5) '_' namesuffix],zeropadstring(i-1,5));
%end


matlabpool close

end