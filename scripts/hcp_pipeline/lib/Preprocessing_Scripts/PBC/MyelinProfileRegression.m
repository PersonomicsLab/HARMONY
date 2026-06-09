function [ output_args ] = MyelinProfileRegression(scalarbasename,lowresmesh,wbcommand)

cii = ciftiopen([scalarbasename '.' lowresmesh 'k_fs_LR.dscalar.nii'],wbcommand);

regprofile=cii;
meancii=mean(cii.cdata); regprofile.cdata=(cii.cdata' - ([meancii ; ones(1,length(meancii))]' * (pinv([meancii ; ones(1,length(meancii))]')*cii.cdata')))';
regmap=cii;
meancii=mean(cii.cdata,2); regmap.cdata=(cii.cdata - ([meancii ones(length(meancii),1)] * (pinv([meancii ones(length(meancii),1)])*cii.cdata)));
%regprofilemap=cii;
%meancii=mean(regprofile.cdata,2); regprofilemap.cdata=(regprofile.cdata - ([meancii ones(length(meancii),1)] * (pinv([meancii ones(length(meancii),1)])*regprofile.cdata)));
%regmapprofile=cii;
%meancii=mean(regmap.cdata); regmapprofile.cdata=(regmap.cdata' - ([meancii ; ones(1,length(meancii))]' * (pinv([meancii ; ones(1,length(meancii))]')*regmap.cdata')))';

%regprofile.cdata = regprofile.cdata + mean(meancii);

ciftisave(regprofile,[scalarbasename '_regprofile.' lowresmesh 'k_fs_LR.dscalar.nii'],'wb_command');
ciftisave(regmap,[scalarbasename '_regmap.' lowresmesh 'k_fs_LR.dscalar.nii'],'wb_command');
%ciftisave(regprofilemap,[scalarbasename '_regprofilemap.' lowresmesh 'k_fs_LR.dscalar.nii'],'wb_command');
%ciftisave(regmapprofile,[scalarbasename '_regmapprofile.' lowresmesh 'k_fs_LR.dscalar.nii'],'wb_command');

end

