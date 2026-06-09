function [ output_args ] = ClassifierPerformance(parcellation,txtfiles,statsfiles,matlabout,wbcommand)
%Check each area in each individual vs original area.  Count as a
%successful detection each area that is between 1/2 and 2x the size as the
%original area.  Map a parcellated map of this metric "detection rate"

%For areas with a high detection rate of at least 75% in the low dim, check
%each detected area vs group average area to determine "misalginment rate"
%(less than 25% overlap with group definition.  Make a parcellated map of
%this metric.  Set poorly detected areas to zero.  Compute overlap as
%(Individual * Group) ./ Group

%Check often misaligned but detectable areas vs low dim dataset for quality
%of misaligned areas. Find those areas that are successfully detected in
%low dim but are also clearly misaligned (less than 25% overlap with group
%definition). Check that the highdim definition agrees with the low dim
%definition by at least 75% overlap

MinPercentSize=0.33; %in decimal form
MaxPercentSize=3; %in decimal form
DetectionRateThresh=0.50; %in decimal form
MisalignmentThresh=0.25; %in decimal form
MisalignmentRateThresh=0.025; %in decimal form
MisalignmentOverlapThresh=0.75; %in decimal form
LowDimIndex=1; %integer should be 1

parcellation=ciftiopen(parcellation,wbcommand);
OrigNumVertices=single(zeros(max(parcellation.cdata),1));
for i=1:max(parcellation.cdata)
    OrigNumVertices(i)=length(find(parcellation.cdata==i));
    Areas(:,i)=parcellation.cdata==i;
end

fid = fopen(txtfiles);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};

for i=1:length(txtfileArray) %namestrings
    txtfilename = txtfileArray{i,1}
    fidi = fopen(txtfilename);
    txtfileArrayi = textscan(fidi,'%s');
    txtfileArrayi = txtfileArrayi{1,1};
    for j=1:length(txtfileArrayi) %areas
        areafilename = txtfileArrayi{j,1}
        area=ciftiopen(areafilename,wbcommand);
        AreasArray(i,j,:,:)=area.cdata'; %subjects X grayordiantes
    end
    clear txtfileArrayi
end
clear txtfileArray

fid = fopen(statsfiles);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};

for i=1:length(txtfileArray)
    statsfilename{i} = txtfileArray{i,1}
    statsfile{i}=ciftiopen(statsfilename{i},wbcommand);
    statsfile{i}.cdata=[statsfile{i}.cdata(:,1:2) single(zeros(max(parcellation.cdata),3))];
end
clear txtfileArray

for i=1:size(AreasArray,1) %namestrings
    for j=1:size(AreasArray,2) %areas
        for k=1:size(AreasArray,3) %subjects
            if (sum(AreasArray(i,j,k,:),4)>(OrigNumVertices(j)*MinPercentSize) && sum(AreasArray(i,j,k,:),4)<(OrigNumVertices(j)*MaxPercentSize))
                DetectionArray(i,j,k)=1;
            else
                DetectionArray(i,j,k)=0;
            end
        end
        DetectionRateArray(i,j)=mean(DetectionArray(i,j,:),3);
    end
    statsfile{i}.cdata(:,3)=DetectionRateArray(i,:)';
end

for i=1:size(AreasArray,1) %namestrings
    for j=1:size(AreasArray,2) %areas
        for k=1:size(AreasArray,3) %subjects
            if (DetectionArray(i,j,k)==1) && (MisalignmentThresh>(sum(squeeze((AreasArray(i,j,k,:))).*Areas(:,j))./sum(Areas(:,j)))) %Compute Overlap
                MisalignmentArray(i,j,k)=1;
            else
                MisalignmentArray(i,j,k)=0;
            end
        end
        if DetectionRateArray(i,j)>DetectionRateThresh
            MisalignmentRateArray(i,j)=mean(MisalignmentArray(i,j,:),3);
        else
            MisalignmentRateArray(i,j)=0;
        end
    end
    statsfile{i}.cdata(:,4)=MisalignmentRateArray(i,:)';
end

c=single(zeros(size(AreasArray,2),1));
for i=1:size(AreasArray,1) %namestrings
    for j=1:size(AreasArray,2) %areas
        if (DetectionRateArray(i,j)>DetectionRateThresh) && (MisalignmentRateArray(i,j)>MisalignmentRateThresh)
            for k=1:size(AreasArray,3) %subjects
                if (DetectionArray(i,j,k)==1) && (MisalignmentArray(i,j,k)==1) && (MisalignmentOverlapThresh<(sum(squeeze((AreasArray(i,j,k,:))).*squeeze((AreasArray(LowDimIndex,j,k,:))))./sum(squeeze((AreasArray(LowDimIndex,j,k,:)))))) %Compute Overlap with first namestring (lowdim)
                    MisalignedOverlapArray(i,j,k)=1;
                    if (i==1)
                        %disp([num2str(i) ' ' num2str(j) ' ' num2str(k)]);
                        c(j)=c(j)+1;
                    end
                else
                    MisalignedOverlapArray(i,j,k)=0;
                end
            end
            if c(j)>0
                MisalignedOverlapRateArray(i,j)=sum(MisalignedOverlapArray(i,j,:),3)./c(j);
            else
                MisalignedOverlapRateArray(i,j)=0;
            end
        else
            MisalignedOverlapArray(i,j,:)=single(zeros(size(AreasArray,3),1));
            MisalignedOverlapRateArray(i,j)=0;
        end
    end
    statsfile{i}.cdata(:,5)=MisalignedOverlapRateArray(i,:)';
end


for i=1:size(AreasArray,1) %namestrings
    ciftisavereset(statsfile{i},statsfilename{i},wbcommand);
end

save(matlabout,'DetectionRateArray','MisalignmentRateArray','MisalignedOverlapRateArray','DetectionArray','MisalignmentArray','MisalignedOverlapArray');

end

