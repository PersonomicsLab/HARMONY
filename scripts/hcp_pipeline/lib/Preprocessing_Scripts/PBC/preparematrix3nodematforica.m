function [ ] = preparematrix3nodematforica(dir,hemispheresSTRING,results,indirectiteration)
%Convert matrix3 node matrix to be read by melodic

    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    for h = 1:length(hemispheres(:,1))
        hemisphere = hemispheres(h,:);
        resultdir = [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results'];
        
        load([resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration)]);
        fdt_node_mat = single(fdt_node_mat);
        unix(['LD_LIBRARY_PATH=/usr/lib:$LD_LIBRARY_PATH; fslcreatehd ' num2str(length(fdt_node_mat)) ' 1 1 ' num2str(length(fdt_node_mat)) ' 1 1 1 1 0 0 0 16 ' resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration) '.nii.gz']);
        nii = niigzopen([resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration)]);
        nii.img = fdt_node_mat;
        niigzsave(nii,[resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration)]);
        unix(['LD_LIBRARY_PATH=/usr/lib:$LD_LIBRARY_PATH; fslcreatehd ' num2str(length(fdt_node_mat)) ' 1 1 1 1 1 1 1 0 0 0 16 ' resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration) '_mask.nii.gz']);
        nii = niigzopen([resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration) '_mask']);
        nii.img = ones(length(fdt_node_mat),1);
        niigzsave(nii,[resultdir '/fdt_matrix3_nodes_' num2str(indirectiteration) '_mask']);
    end

end

