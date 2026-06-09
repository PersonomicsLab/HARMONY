Subjlist=regexp('AC_Subject_01_Day1 AC_Subject_01_Day2 AC_Subject_03_Day1 AC_Subject_03_Day2 AC_Subject_04_Day1 AC_Subject_04_Day2 AC_Subject_06_Day1 AC_Subject_06_Day2 AC_Subject_07_Day1 AC_Subject_07_Day2 AC_Subject_09_Day1 AC_Subject_09_Day2 AC_Subject_11_Day1 AC_Subject_11_Day2 AC_Subject_12_Day1 AC_Subject_12_Day2', '\ ', 'split');
StudyFolder='/media/2TBA/PetersenCollaberation/BestSubjects';
CommonFiles='/media/2TBA/PetersenCollaberation/CommonFiles';
sigma='3';

Hemispheres = ['L';'R'];

for h = 1:length(Hemispheres(:,1))
    hemisphere = Hemispheres(h,:);

    corrmat = gifti([StudyFolder '/' char(Subjlist{1}) '/ForFreeSurfer/Results/' hemisphere '_fcMRI_Results/funccon_corr_zmap_1.gii']);
    corrmat = corrmat.cdata;
    corrmatsum = corrmat;
    clear corrmat

    for s = 2:length(Subjlist)
        corrmat = gifti([StudyFolder '/' char(Subjlist{1}) '/ForFreeSurfer/Results/' hemisphere '_fcMRI_Results/funccon_corr_zmap_1.gii']);
        corrmat = corrmat.cdata;
        corrmatsum = corrmatsum + corrmat;
        clear corrmat
    end
    corrmatavg = corrmatsum ./ length(Subjlist);
    clear corrmatsum
    outputfilename = ['PetersenCollaberation_' hemisphere '_AvgCorrelationsOffcMRI_20k_fs_LR'];
    gradfilename = ['PetersenCollaberation_' hemisphere '_AvgCorrelationsOffcMRI_grad_20k_fs_LR'];
    cd(CommonFiles)
    save(gifti(corrmatavg),[outputfilename '.gii'],'ExternalFileBinary');
    RAND=randi(10000);
    unix(['/media/2TBA/PetersenCollaberation/Scripts/CalculateGradientOnSuperComputerShort.sh ' CommonFiles ' ' outputfilename ' ' gradfilename ' boxcar . true /fsaverage_LR20k/PetersenCollaberation.' hemisphere '.midthickness.20k_fs_LR.coord.gii /fsaverage_LR20k/PetersenCollaberation.' hemisphere '.20k_fs_LR.topo.gii ' sigma ' ' num2str(RAND)]);
end

%
%Trap here or deform later?