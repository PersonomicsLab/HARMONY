function [ ] = FormMatrix3(dir,hemispheresSTRING,results,numparalell,meshsize,meshname,makeautoloader)
%Form Matrix3 From Paralellization
%   Detailed explanation goes here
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
        fdt_mat = single(zeros(meshsize,meshsize));
        for i = 1:numparalell
            i
            dot = load([dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/' num2str(i) '_fdt_matrix3.dot']);
            X = spconvert(dot);
            mat = single(full(X+X'));
            clear X dot
            fdt_mat = single(fdt_mat + mat);
            clear mat
        end
        fdt_matname= [dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/fdt_matrix3'];
        save(gifti(fdt_mat),[fdt_matname '.gii'],'ExternalFileBinary');
        if strcmp(makeautoloader, 'true')
            MakeAutoloader(fdt_mat,[dir '/ForFreeSurfer/Results/' hemisphere '_' results '_Results/Metrics'],[meshname 'k_fs_LR']);
        end
        clear fdt_mat
        %save(fdt_matname,'fdt_mat','-v7.3');
    end
end

