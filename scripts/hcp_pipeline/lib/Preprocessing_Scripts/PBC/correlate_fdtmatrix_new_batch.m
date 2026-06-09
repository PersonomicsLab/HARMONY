function [rhomat] = correlate_fdtmatrix_new_batch(dir,hemispheresSTRING,results)
%Create weighted four fiber matrix
    
    switch hemispheresSTRING
        case 'L R'
            hemispheres = ['L';'R'];
        case 'L'
            hemispheres = 'L';
        case 'R'
            hemispheres = 'R';
    end
    
    matricies = ['f';'i'];
    
    directindirect = {'direct' 'indirect'};

    for h = 1:length(hemispheres(:,1))
        h
        for di = 1:length(directindirect(1,:))
            di

            %Read in subject directory and fdt coordinates
            resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) results];

            for m = 1:length(matricies(:,1))
                m
                %Read in matrix to be correlated
                fdt_mat = niigzopen([resultdir '/sfdt_matrix2'  matricies(m,:) '_' char(directindirect(1,di))]);
                mat = double(fdt_mat.img)';%Transpose
                fdt_mat.img = 0;
                rhomat = fdt_mat;
                rhomatname =[resultdir '/sfdt_matrix2'  matricies(m,:) '_' char(directindirect(1,di)) '_rho'];
                [rhomat.img] = corrcoef(mat);

                rhomat.hdr.dime.datatype = 16;
                rhomat.hdr.dime.dim(2) = length(rhomat.img(:,1));
                rhomat.hdr.dime.dim(3) = length(rhomat.img(1,:));
                %Save correlation matrix 
                niigzsave(rhomat, rhomatname);
                clear fdt_mat mat rhomat rhomatname
            end
        end
        
        %fdt_matf = niigzopen([resultdir '/sfdt_matrix2'  matricies(1,:)]);
        %fdt_mati = niigzopen([resultdir '/sfdt_matrix2'  matricies(2,:)]);
        %fdt_mat = [fdt_matf fdt_mati];
        %clear fdt_matf fdt_mati
        %mat = double(fdt_mat.img)';%Transpose
        %fdt_mat.img = 0;
        %rhomat = fdt_mat;
        %rhomatname =[resultdir '/sfdt_matrix'  matricies(1,:) matricies(2,:) '_rho'];
        %[rhomat.img] = corrcoef(mat);
            
        %rhomat.hdr.dime.datatype = 16;
        %rhomat.hdr.dime.dim(2) = length(rhomat.img(:,1));
        %rhomat.hdr.dime.dim(3) = length(rhomat.img(1,:));
        %Save correlation matrix 
        %niigzsave(rhomat, rhomatname);
        %clear fdt_mat mat rhomat rhomatname

    end

end
