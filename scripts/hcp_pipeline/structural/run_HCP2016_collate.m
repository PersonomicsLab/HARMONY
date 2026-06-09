%run with matlab -nodisplay -nojvm -batch IDPsBasicOutputNotesStructuralOnly
%run with matlab -nodisplay -nojvm -batch run_HCP2016FS_collate
% Define variables
STUDY = 'STACT';
Project = ['CCF_' STUDY '_STG'];
StudyFolder = ['/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/pre-idps/structural/unharmonized/MMP1.0/' Project];
SUBJLISTS = '/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/subject_lists';
PROJDIR = ['/ceph/intradb/archive/CinaB/' Project];
LIB = '/ceph/chpc/shared/janine_bijsterbosch_group/Harmony/scripts/unharmonized/lib';
addpath(LIB, fullfile(LIB, 'cifti-matlab'));

CorticalLabels=ciftiopen(fullfile(LIB, 'Q1-Q6_RelatedValidation210.CorticalAreas_dil_Final_Final_Areas_Group_Colors.32k_fs_LR.dlabel.nii'),'wb_command');
CorticalAndSubcorticalLabels=ciftiopen(fullfile(LIB, '210V_MPM_with_Atlas_ROIs2.32k_fs_LR.dlabel.nii'),'wb_command');

% Determine session list based on study
if ismember(STUDY, {'HCA', 'HCD', 'HCP_1200'})
    % Read subject list from file
    filename = fullfile(SUBJLISTS, [STUDY 'Controls']);
    fid = fopen(filename, 'r');
    sessions_col = textscan(fid, '%s');
    fclose(fid);
    sessions_col = sessions_col{1};        % Extract from cell wrapper
    sessions_col = sessions_col(:);        % Ensure column cell array
else
   files = dir(fullfile(PROJDIR, '*_MR'));
   folder_names = {files([files.isdir]).name};
   folder_names = setdiff(folder_names, {'.', '..'});
    % Convert to column cell array
   sessions_col = folder_names(:);
end


%Subjlist={'CONN009';'CONN047';'CONN076';'CONN118'}


%Subjlist={'NDARZJ558XA7';'NDARZL315ZRQ'}%;'NDARZM711THA';'NDARZN877YYQ';'NDARZP892XY9';'NDARZW884MZC';'NDARZY521CWK'}
Subjlist = regexprep(sessions_col, '_MR$', '')


%Cortical Structural IDPs

Volumes=NaN(length(Subjlist),max(CorticalLabels.cdata),'single');
Areas=NaN(length(Subjlist),max(CorticalLabels.cdata),'single');
Thicknesses=NaN(length(Subjlist),max(CorticalLabels.cdata),'single');
ThicknessesSTD=NaN(length(Subjlist),max(CorticalLabels.cdata),'single');
Myelin=NaN(length(Subjlist),max(CorticalLabels.cdata),'single');
MyelinSTD=NaN(length(Subjlist),max(CorticalLabels.cdata),'single');
MyelinCovariates=NaN(length(Subjlist),5,'single');

parfor i=1:length(Subjlist)
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/fsaverage_LR32k/' Subjlist{i} '_MR.CorticalVolume_MSMAll_210V_MPM.32k_fs_LR.pscalar.nii'];
    if exist(File,'file')
        cii=ciftiopen(File,'wb_command');
        Volumes(i,:)=cii.cdata';
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/fsaverage_LR32k/' Subjlist{i} '_MR.midthickness_MSMAll_va_210V_MPM.32k_fs_LR.pscalar.nii'];
    if exist(File,'file')
        cii=ciftiopen(File,'wb_command');
        Areas(i,:)=cii.cdata';
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/fsaverage_LR32k/' Subjlist{i} '_MR.thickness_MSMAll_210V_MPM.32k_fs_LR.pscalar.nii'];
    if exist(File,'file')
        cii=ciftiopen(File,'wb_command');
        Thicknesses(i,:)=cii.cdata';
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/fsaverage_LR32k/' Subjlist{i} '_MR.thickness_MSMAll_210V_MPM_std.32k_fs_LR.pscalar.nii'];
    if exist(File,'file')
        cii=ciftiopen(File,'wb_command');
        ThicknessesSTD(i,:)=cii.cdata';
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/fsaverage_LR32k/' Subjlist{i} '_MR.MyelinMap_BC_MSMAll_210V_MPM.32k_fs_LR.pscalar.nii'];
    if exist(File,'file')
        cii=ciftiopen(File,'wb_command');
        Myelin(i,:)=cii.cdata';
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/fsaverage_LR32k/' Subjlist{i} '_MR.MyelinMap_BC_MSMAll_210V_MPM_std.32k_fs_LR.pscalar.nii'];
    if exist(File,'file')
        cii=ciftiopen(File,'wb_command');
        MyelinSTD(i,:)=cii.cdata';
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/T1w/BC_stats.txt'];
    if exist(File,'file')
        txt=load(File);
        Var=txt(1:4); %Store only first 4 columns
    end
    File=[StudyFolder '/' Subjlist{i} '_MR/MNINonLinear/BCSFStats.txt'];
    if exist(File,'file')
        txt=load(File);
        MyelinCovariates(i,:)=[Var txt(20)]; %Store only 20th column per original HCA analysis for Glasser et al., 2022 Neuroimage
    end
end

Header=struct2cell(CorticalLabels.diminfo{1,2}.maps.table);
Header=squeeze(Header(1,1,:))';
IDP=num2cell(Volumes);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Volumes.csv'],'delimiter',',');

Header=struct2cell(CorticalLabels.diminfo{1,2}.maps.table);
Header=squeeze(Header(1,1,:))';
IDP=num2cell(Areas);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Surface_Areas.csv'],'delimiter',',');

Header=struct2cell(CorticalLabels.diminfo{1,2}.maps.table);
Header=squeeze(Header(1,1,:))';
IDP=num2cell(Thicknesses);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Thicknesses.csv'],'delimiter',',');

Header=struct2cell(CorticalLabels.diminfo{1,2}.maps.table);
Header=squeeze(Header(1,1,:))';
IDP=num2cell(ThicknessesSTD);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Thicknesses_STD.csv'],'delimiter',',');

Header=struct2cell(CorticalLabels.diminfo{1,2}.maps.table);
Header=squeeze(Header(1,1,:))';
IDP=num2cell(Myelin);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Myelin.csv'],'delimiter',',');

Header=struct2cell(CorticalLabels.diminfo{1,2}.maps.table);
Header=squeeze(Header(1,1,:))';
IDP=num2cell(MyelinSTD);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Myelin_STD.csv'],'delimiter',',');

Header={'','Threshold','Smoothing','CorrectionFraction','Slope','CSF20thPercentile'};
IDP=num2cell(MyelinCovariates);
IDP=[Subjlist IDP];
IDP=[Header ; IDP];
ds = cell2dataset(IDP);
export(ds,'file',[StudyFolder '/Cortical_Areal_Myelin_Covariates.csv'],'delimiter',',');

