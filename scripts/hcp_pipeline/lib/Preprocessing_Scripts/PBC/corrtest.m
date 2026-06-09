function [coef] = corrtest(varargin)
%Specialized correlation coefficient function

    hemispheres = ['L';'R'];
    dir = '/media/750GB/Pittsburgh_Competition/Subject1';
    
    for h = 1:length(hemispheres(:,1))
        
        %Read in subject directory and fdt coordinates
        resultdir = [dir '/ForFreeSurfer/Results/' hemispheres(h,:) '_FreeSurferWhiteMatterSurface3_Results'];
        coords = niigzopen([resultdir '/1/coords_for_fdt_matrix1']);
        X = coords.img(:,1)+1;
        Y = coords.img(:,2)+1;
        Z = coords.img(:,3)+1;
        
        for m = 1:2
            
            %Read in first fiber and fiber weight
            fdt_mat = niigzopen([resultdir '/1/fdt_matrix' num2str(m)]);
            x = fdt_mat.img;
            coef = zeros(size(x));
            
            for i = 1:length(x)
                i
                % loop from 1:p2 for corr(x,y), from 1:i for corr(x)
                for j = 1:length(x)
                    j
                    xi = x(:,i);
                    xj = x(:,j);
                    
                    x0 = xi - mean(xi);
                    y0 = yj - mean(yj);
                    coef(i,j) = (x0./norm(x0))' * (y0 ./ norm(y0));
                end
            end
        end
    end