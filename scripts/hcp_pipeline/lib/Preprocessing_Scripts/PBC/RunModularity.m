function [ output_args ] = RunModularity(StudyFolder,Subject,LowResMesh,Hemisphere,Parcellation,wbcommand,ColorsFile,ColorName,Thresholds,KeyAreas,pconnbasename,GitRepo)

parpool
pconn = ciftiopen(pconnbasename,wbcommand);
Colors = load(ColorsFile);

thrs = textscan(Thresholds,'%s','delimiter','@');
thrs = [str2num(thrs{1,1}{1,1}):str2num(thrs{1,1}{2,1}):max(max(pconn.cdata))];

parfor i=1:length(thrs)
    thr = thrs(i); 
    data = pconn.cdata; 
    data(pconn.cdata < thr) = 0; 
    [Ci(:,i) Q(i)] = modularity_und(data,1)
end

max(max(Ci))

keys = textscan(KeyAreas,'%s','delimiter','@');
for i=1:length(keys{1,1})
    for j=1:length(thrs)
        otherval = Ci(str2num(keys{1,1}{i,1}),j);
        if otherval > i
            keylogical=Ci(:,j)==otherval; %What is currently in the key spot
            otherlogical=Ci(:,j)==i; %What is in the spot the key is moving to
            Ci(keylogical,j)=i;
            Ci(otherlogical,j)=otherval;
        end    
    end
end

for i=1:length(thrs)
    colors{i} = single(zeros(length(pconn.cdata),4));
    for j=1:length(pconn.cdata)
        %Ci(j,i)
        colors{i}(j,:)=Colors(Ci(j,i),1:4);
    end
end

parfor i=1:length(thrs)
    i
    thr = thrs(i); 
    ccolors=colors{i};
    dlmwrite([StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp' num2str(thr) '.txt'],ccolors,' ');
    unix([GitRepo '/RecolorHemisphericParcellation.sh ' StudyFolder ' ' Subject ' ' Hemisphere ' ' LowResMesh ' ' Parcellation ' ' wbcommand ' ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp' num2str(thr) '.txt ' ColorName '_thr' num2str(thr)]);    
    unix(['rm ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp' num2str(thr) '.txt']);
end
dlmwrite([StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Rangetmp.txt'],thrs,' ');
delete(gcp)
end

