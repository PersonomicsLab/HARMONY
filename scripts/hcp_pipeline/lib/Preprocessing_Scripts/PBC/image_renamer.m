function image_renamer(varargin)
%Batch for converting gradient maps to border files

    hemispheres = ['L';'R'];
    subdir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    
    for h = 1:length(hemispheres(:,1))


        resultdir = [subdir '/ForFreeSurfer/Results/fcMRI_Results/FromAlex'];
        IJK = load([subdir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results_pd/IJKfromXYZ_3mm_fcconvert']);

        atlas = IJK.IJK;

            for i=1:length(atlas(:,1))
                i
                fcnameimg = [resultdir '/subject_p00_d1_all_sliced_' num2str(atlas(i,4)) '_' num2str(atlas(i,5)) '_' num2str(atlas(i,6)) '_d3mm_corcoef_zfrm_zscore.4dfp.img'];
                fcnameifh = [resultdir '/subject_p00_d1_all_sliced_' num2str(atlas(i,4)) '_' num2str(atlas(i,5)) '_' num2str(atlas(i,6)) '_d3mm_corcoef_zfrm_zscore.4dfp.ifh'];
                newfcnameimg = [resultdir '/' hemispheres(h,:) '/Voxel' num2str(i) '__' num2str(atlas(i,1)) '_' num2str(atlas(i,2)) '_' num2str(atlas(i,3)) '.4dfp.img'];
                newfcnameifh = [resultdir '/' hemispheres(h,:) '/Voxel' num2str(i) '__' num2str(atlas(i,1)) '_' num2str(atlas(i,2)) '_' num2str(atlas(i,3)) '.4dfp.ifh'];
                system(['mv ' fcnameimg ' ' newfcnameimg]);
                system(['mv ' fcnameifh ' ' newfcnameifh]);
            end
    
    end

end

    