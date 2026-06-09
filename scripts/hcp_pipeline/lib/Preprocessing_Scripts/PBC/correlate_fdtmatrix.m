function [rhomat] = correlate_fdtmatrix(varargin)
%Create weighted four fiber matrix
    
    hemispheres = ['L';'R'];
    %hemispheres = ['L'];
    dir = '/media/1TB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results_pd'];
        
        for m = 2
            
            %Read in matrix to be correlated
            %fdt_mat = niigzopen([resultdir '/newfdt_matrix' num2str(m)]);
            fdt_mat = load([resultdir '/gausssmoothnewaddnormfdt_matrix' num2str(m)]);
            rhomat = fdt_mat.newfdt;
            mat = double(rhomat)';
            %mat = fdt_mat.squareROI_matrix';
            rhomatname =[resultdir '/gausssmoothnewaddnormfdt_matrix' num2str(m) '_rho'];
            %pvalmatname =[resultdir '/fdt_matrix' num2str(m) '_pval'];
            [rhomat.img] = corrcoef(mat);
            
            rhomat.hdr.dime.datatype = 16;
            rhomat.hdr.dime.dim(2) = length(rhomat.img(:,1));
            rhomat.hdr.dime.dim(3) = length(rhomat.img(1,:));
            %Save correlation matrix 
            %niigzsave(rhomat, rhomatname);
            save(rhomatname,'rhomat');
            %niigzsave(pvalmat,pvalmatname);
            clear fdt_mat mat rhomat rhomatname
        end
    end

end
