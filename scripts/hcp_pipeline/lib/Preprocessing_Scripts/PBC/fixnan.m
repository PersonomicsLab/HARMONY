function [A] = fixnan(A)

A(isnan(A))=0;

end

