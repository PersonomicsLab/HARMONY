function [ output_args ] = RunArealClustering(StudyFolder,Subject,LowResMesh,KeyHemisphere,Parcellation,wbcommand,ColorsFile,ColorName,Thresholds,KeyAreas,pconnbasename,ClusteringType,GitRepo)

parpool
pconn = ciftiopen([pconnbasename '.pconn.nii'],wbcommand);
Colors = load(ColorsFile);

switch ClusteringType
    
    case 'Hierarchical'

        [reorder linkages] = nets_hierarchy(double(pconn.cdata),double(pconn.cdata),[1:1:length(pconn.cdata)],'');

        clear ownind
        for i=1:length(pconn.cdata)
            ownind{i,1} = i;
        end

        clear clusters
        clusters{1,1} = ownind;
        for i=1:size(linkages,1)
            clusters{i + 1,1} = clusters{i,1};
            clusters{i + 1,1}{i + length(pconn.cdata)} = [clusters{i,1}{linkages(i, 1)} clusters{i,1}{linkages(i, 2)}];
            clusters{i + 1,1}{linkages(i, 1)} = {};
            clusters{i + 1,1}{linkages(i, 2)} = {};
        end

        Ci=single(zeros(length(pconn.cdata),length(Colors)));
        Values=single(zeros(length(Colors),1));
        Values(1)=Inf;

        n=1;
        for i=length(clusters):-1:length(clusters)-length(Colors)+1
            cluster=clusters{i,1};
            cluster=cluster(~cellfun('isempty',cluster));
            for j=1:n
                Ci(cluster{j,1},n)=j;
            end
            n=n+1;
            Values(n)=linkages(i-1, 3);
        end
        Values=Values(1:end-1);

        %for i=1:size(linkages,1)
        %    ownind{i + length(pconn.cdata),1} = [ownind{linkages(i, 1),1} ownind{linkages(i, 2),1}];
        %end


        keys = textscan(KeyAreas,'%s','delimiter','@');
        for i=1:length(keys{1,1})
            for j=1:size(Ci,2)
                otherval = Ci(str2num(keys{1,1}{i,1}),j);
                if otherval > i
                    keylogical=Ci(:,j)==otherval; %What is currently in the key spot
                    otherlogical=Ci(:,j)==i; %What is in the spot the key is moving to
                    Ci(keylogical,j)=i;
                    Ci(otherlogical,j)=otherval;
                end    
            end
        end

        for i=1:size(Ci,2)
            colors{i} = single(zeros(length(pconn.cdata),4));
            for j=1:length(pconn.cdata)
                colors{i}(j,:)=Colors(Ci(j,i),1:4);
            end
        end
        
        NumCluster=size(Ci,2);
        Values=Values;

    case 'Modularity'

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
        
        NumCluster=length(thrs);
        Values=thrs;
end

%Reorder not implemented for Modularity

dlmwrite([pconnbasename '_' ColorName '.txt'],reorder,' ');

unix([GitRepo '/ReorderParcellatedFile.sh ' pconnbasename ' .pconn.nii ' ColorName ' ' pconnbasename '_' ColorName '.txt ' wbcommand]);

parfor i=1:NumCluster
    Value = Values(i); 
    ccolors=colors{i};
    dlmwrite([StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp' num2str(Value) '.txt'],ccolors,' ');
    unix([GitRepo '/RecolorParcellation.sh ' StudyFolder ' ' Subject ' ' LowResMesh ' ' Parcellation ' ' wbcommand ' ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp' num2str(Value) '.txt ' ColorName '_thr' num2str(Value)]);    
    unix(['rm ' StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Colorstmp' num2str(Value) '.txt']);
end
dlmwrite([StudyFolder '/' Subject '/MNINonLinear/fsaverage_LR' LowResMesh 'k/Rangetmp.txt'],Values,' ');
delete(gcp)

two=1+1;
        
end

