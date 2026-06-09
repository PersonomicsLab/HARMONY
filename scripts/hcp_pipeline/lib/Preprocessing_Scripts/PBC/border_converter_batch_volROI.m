function border_converter_batch_volROI(subdir)
%Batch for converting gradient maps to border files

hemispheres = ['L';'R'];
%dir = '/media/1TB/Pittsburgh_Competition/';
%subdir = '/media/1TB/Pittsburgh_Competition/Subject1';
%subject = '0';

    for h = 1:length(hemispheres(:,1))
%for h = 1
    %resultdir = [dir '/ForAlex/old/dti_and_eta_results/'];

    resultdir = [subdir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface_Results_pd/'];
    atlas = load([subdir '/FromAlex/' hemispheres(h,:) '_full_3mm_int_border.mat']);
    %atlas = load([subdir '/ForCaret/' hemispheres(h,:) '_full_3mm_int_border']);
    %basename = [resultdir 'normsubject_p0' subject '_' hemispheres(h,:) '_dti+eta_gradientmap'];
    %basename = [resultdir 'normsubject_p0' subject '_D1_PALS_' hemispheres(h,:) '_full_3mm_3mmROIs_dti_m2_smoothed_corr_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
    basename = [resultdir 'normsfdt_matrix2_3mmROIs_rho_gradientFilter_nonMaxSup_sigma0.85_magThres0_sdThres0_edge_grids.mat'];
    
    fileprefix = basename;
    inpt_mat = load(basename);
    
    %input_matrix = inpt_mat.norm_eta_dti;
    input_matrix = inpt_mat.normdtigrad;
    %input_matrix = inpt_mat.dtiEdges;
    node_atlas = atlas.node_atlas;
    m = length(node_atlas(:,1));
    %subjectstr = ['p0' subject];
    
    fc_areas_Border_maker_v5_2_continuous(input_matrix,-2,5,'disabled','jet',64,basename,fileprefix,'real',hemispheres(h,:),'full',3,node_atlas,m);
    end
end
    