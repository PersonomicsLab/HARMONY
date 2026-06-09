function [] = ApplyMLPClassifier(InputDense,InputDenseGrad,InputParcellation,Surface,VertexAreas,wbcommand,InputClassifier,OutputClassifier,Areas,AreaNames,FileNames,InputFeatureNames,InputFeatureMask,hiddenfile)

Distance=30; %In mm
FeatureCategories=load(InputFeatureMask);

FirstVisuotopicFeature=max(FeatureCategories);

InputParcellation = ciftiopen(InputParcellation,wbcommand);

numAreas=max(InputParcellation.cdata);

if ~isempty(strfind(Surface,'.L.'))
    hemisphereword='left';
elseif ~isempty(strfind(Surface,'.R.'))
    hemisphereword='right';
end

fid = fopen(InputDense);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
num=length(txtfileArray);
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
num_GO=size(dscalar.cdata,1);
num_feat=size(dscalar.cdata,2);
data=single(zeros(size(dscalar.cdata,1),size(dscalar.cdata,2),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    data(:,:,i)=dscalar.cdata;
end
clear txtfileArray;

fid = fopen(InputDenseGrad);
txtfileArray = textscan(fid,'%s');
txtfileArray = txtfileArray{1,1};
dscalarName = txtfileArray{1,1}
dscalar = ciftiopen([dscalarName],wbcommand);
grad=single(zeros(size(dscalar.cdata,1),size(dscalar.cdata,2),length(txtfileArray)));
for i=1:length(txtfileArray)
    dscalarName = txtfileArray{i,1}
    dscalar = ciftiopen([dscalarName],wbcommand);
    grad(:,:,i)=dscalar.cdata;
end
clear txtfileArray;

hidden=load(hiddenfile);

fid = fopen(FileNames);
txtfileArray = textscan(fid,'%s');

FileNames = txtfileArray{1,1};
clear txtfileArray;

fid = fopen(AreaNames);
txtfileArray = textscan(fid,'%s');

AreaNames = txtfileArray{1,1};
clear txtfileArray;

fid = fopen(Areas);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};
for i=1:length(txtfileArray)
    areas(i) = str2num(txtfileArray{i,1});
end
clear txtfileArray;

parpool
parfor area=areas
    h=1;
    AreaName=AreaNames{area,1};
    FileName=FileNames{area,1};
ROI=InputParcellation;
ROI.cdata=InputParcellation.cdata * 0;   
ROI.cdata(InputParcellation.cdata==area,:)=1;
ciftisavereset(ROI,[OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii'],wbcommand);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii COLUMN ' num2str(Distance) ' ' num2str(Distance) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_DilROI.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);
unix([wbcommand ' -cifti-math "(ROI - 1) * -1" ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI.dscalar.nii -var ROI ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii']);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii COLUMN ' num2str(1) ' ' num2str(1) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI1.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);
unix([wbcommand ' -cifti-dilate ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI.dscalar.nii COLUMN ' num2str(1) ' ' num2str(1) ' ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI1.dscalar.nii -' hemisphereword '-surface ' Surface ' -' hemisphereword '-corrected-areas ' VertexAreas ' -nearest']);
unix([wbcommand ' -cifti-math "ROIOne - ((invROIOne - 1) * -1)" ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_BorderROI.dscalar.nii -var ROIOne ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI1.dscalar.nii -var invROIOne ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI1.dscalar.nii']);
DilROI=ciftiopen([OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_DilROI.dscalar.nii'],wbcommand);
BorderROI=ciftiopen([OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_BorderROI.dscalar.nii'],wbcommand);
DilROIBorderROI=BorderROI.cdata(DilROI.cdata==1,:);
unix(['rm ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_DilROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_ROI1.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_invROI1.dscalar.nii ' OutputClassifier '/' num2str(area) '_' num2str(hidden(h)) '_BorderROI.dscalar.nii']);

mean_data=mean(data,3);
mean_features=mean(mean_data,1);
std_features=squeeze(mean(std(data,[],1),3));
%FeatureCategories=[repmat(1,1,1) repmat(2,1,1) repmat(3,1,num_task_maps) repmat(4,1,num_feat-(1+1+num_task_maps+3+8)) repmat(5,1,3) repmat(6,1,8)];
%std_featuresCatMedian=[repmat(median(std_features(FeatureCategories==1)),1,1) repmat(median(std_features(FeatureCategories==2)),1,1) repmat(median(std_features(FeatureCategories==3)),1,num_task_maps) repmat(median(std_features(FeatureCategories==4)),1,num_feat-(1+1+num_task_maps+3+8)) repmat(median(std_features(FeatureCategories==5)),1,3) repmat(median(std_features(FeatureCategories==6)),1,8)];
std_featuresCatMedian=FeatureCategories*0;
for f=1:max(FeatureCategories)
    std_featuresCatMedian(FeatureCategories==f)=median(std_features(FeatureCategories==f));
end
std_features=std_featuresCatMedian;

real_std_features=squeeze(mean(std(data(:,:,1:num),[],1),3))./std_features;
roi_std_features=squeeze(mean(std(data(DilROI.cdata==1,:,1:num),[],1),3))./std_features;

if area ~=1
    AreaFeatureMask=FeatureCategories<(max(FeatureCategories)+1);
else
    AreaFeatureMask=FeatureCategories<FirstVisuotopicFeature;
end


    %h=1;
    
        disp(['hidden=' num2str(hidden(h))]);
        disp('Start');
        disp(['area=' num2str(area)]);
        disp([AreaName]);

        two=1+1;

        full_in=single(zeros(sum(DilROI.cdata==1)*num,num_feat));
        full_grad=single(zeros(sum(DilROI.cdata==1)*num,num_feat));
        for j=1:num
            full_in(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=data(DilROI.cdata==1,:,j);
            full_grad(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),:)=grad(DilROI.cdata==1,:,j);
        end

        %% Load
         Var=load([InputClassifier '/' num2str(area) '_' AreaName '_' num2str(hidden(h)) '.mat'],'weights1','out_weights1');
         weights1=Var.weights1;
         out_weights1=Var.out_weights1;

    %% Output Classes
        full_in=((full_in(:,AreaFeatureMask)-repmat(mean_features(AreaFeatureMask),length(full_in),1))./repmat(std_features(AreaFeatureMask),length(full_in),1));
        full_grad=(full_grad(:,AreaFeatureMask)./repmat(std_features(AreaFeatureMask),length(full_grad),1));
        a = 1;
        b = 1/10;

        input = [ones(size(full_in,1),1) , full_in]; %append a bias term to all inputs
        V1 = input*weights1; %(147 x num_hid_nodes matrix): each row is a double trial, each column represents the V(j)
        y = a*tanh(b*V1); %y values for hidden layer
        y(:,1) = 1; %apply bias term
        V3 = y*out_weights1; %(147 x num_out_nodes matrix): each row is a double trial, each column represents the V(j)
        output = 1./(1 + exp(-a*V3));
        

        Out=DilROI;
        Out.cdata=single(zeros(num_GO,num));
        for j=1:num
            Out.cdata(DilROI.cdata==1,j)=output(1+((j-1)*sum(DilROI.cdata==1)):sum(DilROI.cdata==1)+((j-1)*sum(DilROI.cdata==1)),1);
        end


        %find derivative at an input with respect to each 
        input = [ones(size(full_in,1),1) , full_in]; %prepend a bias term to all inputs
        V1 = input*weights1;
        y = a*tanh(b*V1);
        %y = Space X 8
        dydi = a * b * sech(b * V1).^2;%for input neurons
        dydx = repmat(dydi,1,1,size(input, 2)) .* permute(repmat(weights1, 1, 1, size(input, 1)), [3, 2, 1]);%for actual inputs
        %dydx = Space X 8 X Features
        y(:,1) = 1; %apply bias term
        V3 = y*out_weights1;
        %output = 1./(1 + exp(-a*V3));
        %output = Space X Classes
        doutdV3 = a * exp(a * V3) ./ (exp(a * V3) + 1).^2;
        doutdy = repmat(doutdV3,1,1,size(out_weights1, 1)) .* permute(repmat(out_weights1, 1, 1, size(input, 1)), [3, 2, 1]);
        %doutdy = Space X Classes X 8
        doutdx = zeros(size(doutdy, 1), size(doutdy, 2), size(input, 2));
        for j = 1:size(doutdy, 1)
            doutdx(j, :, :) = reshape(doutdy(j, :, :), size(doutdy, 2), size(doutdy, 3)) * reshape(dydx(j, :, :), size(dydx, 2), size(dydx, 3));
        end
        %doutdx = Space X Classes X Features
        output=reshape(squeeze(doutdx(:, 1, 2:end)),sum(DilROI.cdata==1),num,sum(AreaFeatureMask));
        gradoutput=reshape(full_grad,sum(DilROI.cdata==1),num,sum(AreaFeatureMask));
        gradoutput=gradoutput.*output;
        outputMax=squeeze(max(output,[],1));
        outputMin=squeeze(min(output,[],1));
        outputLogicalMax=abs(outputMax)>abs(outputMin);
        outputLogicalMin=abs(outputMax)<abs(outputMin);
        outputExtrema=outputMax;
        outputExtrema(outputLogicalMin)=outputMin(outputLogicalMin);
        outputMean=mean(outputExtrema,1);

        gradoutputMax=squeeze(max(gradoutput,[],1));
        gradoutputMin=squeeze(min(gradoutput,[],1));
        outputLogicalMax=abs(gradoutputMax)>abs(gradoutputMin);
        gradoutputLogicalMin=abs(gradoutputMax)<abs(gradoutputMin);
        gradoutputExtrema=gradoutputMax;
        gradoutputExtrema(gradoutputLogicalMin)=gradoutputMin(gradoutputLogicalMin);
        outputMeanGrad=mean(gradoutputExtrema,1);
        
        outputMaps=squeeze(mean(output,2));
        outputgradMaps=squeeze(mean(gradoutput,2));
        OutFeaturesRaw=BorderROI;
        OutFeatures=BorderROI;
        OutFeaturesROI=BorderROI;
        OutFeaturesGrad=BorderROI;
        for j=1:sum(AreaFeatureMask)
            OutFeaturesRaw.cdata(BorderROI.cdata==1,j)=outputMaps(DilROIBorderROI==1,j);
            OutFeatures.cdata(BorderROI.cdata==1,j)=outputMaps(DilROIBorderROI==1,j).*repmat(real_std_features(j),sum(BorderROI.cdata==1),1);
            OutFeaturesROI.cdata(BorderROI.cdata==1,j)=outputMaps(DilROIBorderROI==1,j).*repmat(roi_std_features(j),sum(BorderROI.cdata==1),1);
            OutFeaturesGrad.cdata(BorderROI.cdata==1,j)=outputgradMaps(DilROIBorderROI==1,j);
        end

       %% Save

        ciftisavereset(Out,[OutputClassifier '/' num2str(area) '_' AreaName '_final_area_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_final_area_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_final_area_' num2str(hidden(h)) '.dscalar.nii -name-file ' FileName]);

        ciftisavereset(OutFeaturesRaw,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesRaw_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesRaw_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesRaw_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        ciftisavereset(OutFeatures,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivatives_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivatives_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivatives_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        ciftisavereset(OutFeaturesROI,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesROI_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesROI_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesROI_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);
        ciftisavereset(OutFeaturesGrad,[OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesGrad_' num2str(hidden(h)) '.dscalar.nii'],wbcommand);
        unix([wbcommand ' -cifti-convert-to-scalar ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesGrad_' num2str(hidden(h)) '.dscalar.nii ROW ' OutputClassifier '/' num2str(area) '_' AreaName '_FeatureDerivativesGrad_' num2str(hidden(h)) '.dscalar.nii -name-file ' InputFeatureNames]);

        disp(['area=' num2str(area)]);
        disp([AreaName]);
        disp(['h=' num2str(hidden(h))]);
        disp('Finished');

end
delete(gcp('nocreate'));
end
