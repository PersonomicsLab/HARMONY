function [coef] = corrtester(varargin)
%Specialized correlation coefficient function
    
    if nargin<1
        x = '/media/750GB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Result/fdt_matrix1';
    else
        x = double(varargin{1});
    end
    
    coef = zeros(size(x));

    for i = 1:length(x)
         i
         % loop from 1:p2 for corr(x,y), from 1:i for corr(x)
         for j = 1:length(x)
              xi = x(:,i);
              xj = x(:,j);

              x0 = xi - mean(xi);
              y0 = xj - mean(xj);
              coef(i,j) = (x0./norm(x0))' * (y0 ./ norm(y0));
         end
    end
end
