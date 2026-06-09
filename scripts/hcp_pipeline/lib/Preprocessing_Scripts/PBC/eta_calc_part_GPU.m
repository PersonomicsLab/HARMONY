function eta_matrix=eta_calc_part(input_matrix)

frac = 100;
zmap=input_matrix;
fracsize = length(zmap(:,1))/frac;
remain = length(zmap(:,1)) - (frac * floor(fracsize));

for n = 1:frac
    n
    fractions(:,:,n) = zmap(n*fracsize-fracsize+1:n*fracsize,:);
end

if remain>0
    remainfraction = zmap(frac*floor(fracsize):frac*floor(fracsize)+remain,:);
else
end

m=size(fractions,1);

eta_matrix=zeros(length(zmap(:,1)),'single');
for i = 1:frac
    i
    %fracpieceA = GPUsingle(fractions(:,:,i));
    fracpieceA = fractions(:,:,i);
    for j = i:frac
        %fracpieceB = GPUsingle(fractions(:,:,j));
         fracpieceB = fractions(:,:,j);   
         %eta_matrix_piece = GPUsingle(zeros(fracsize));
         eta_matrix_piece = zeros(fracsize);
            for p=1:m
                p
                for s=p:m
                %
                % mean correlation value over all locations in both images
                Mgrand  = (mean(fracpieceA(p,:)) + mean(fracpieceB(s,:)))/2;
                %
                % mean value matrix for each location in the 2 images
                Mwithin = (fracpieceA(p,:)+fracpieceB(s,:))/2;
                SSwithin = sum((fracpieceA(p,:)-Mwithin).^2) + sum((fracpieceB(s,:)-Mwithin).^2);
                SStot    = sum((fracpieceA(p,:)-Mgrand ).^2) + sum((fracpieceB(s,:)-Mgrand ).^2);
                %
                % N.B. SStot = SSwithin + SSbetween so eta can also be written as SSbetween/SStot
                eta_matrix_piece(p,s) = 1 - SSwithin/SStot;
                eta_matrix_piece(s,p)=eta_matrix_piece(p,s);
                end
            end
        
        eta_matrix(i*fracsize-fracsize+1:i*fracsize,j*fracsize-fracsize+1:j*fracsize) = eta_matrix_piece;
        eta_matrix(j*fracsize-fracsize+1:j*fracsize,i*fracsize-fracsize+1:i*fracsize) = eta_matrix_piece';
        clear fracpieceB eta_matrix_piece
    end
    clear fracpieceA
end
end
