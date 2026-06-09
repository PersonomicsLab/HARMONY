function eta_matrix=eta_calc_part(input_matrix)
%Function to split large matrix into smaller fractions, perform
%calculation between all fractions, and rebuild final matrix with output
%from all fractions


frac = 10;
zmap=input_matrix;
fracsizedec = length(zmap(:,1))/frac;
fracsize = floor(fracsizedec);
remain = length(zmap(:,1)) - (frac * floor(fracsize));

%Split matrix into frac number of fractions
for n = 1:frac
    n
    fractions(:,:,n) = zmap(n*fracsize-fracsize+1:n*fracsize,:);

end


%Build a matrix for the remainder rows
if remain>0
    %remainfraction = zmap(frac*floor(fracsize)+1:frac*floor(fracsize)+remain,:);
    remainfraction = GPUsingle(zmap(frac*floor(fracsize)+1:frac*floor(fracsize)+remain,:));
else
end

m=size(fractions,1);

eta_matrix=zeros(length(zmap(:,1)),'single');

%
%Compare each fraction to every other fraction as well as the remainder
time(1:5) = 0
for i = 1:frac+1
%for i = 1
    i
 
    tic;
    if i == frac+1
        %fracpieceA = remainfraction;
        fracpieceA = GPUsingle(remainfraction);
    else
        %fracpieceA = fractions(:,:,i);
        fracpieceA = GPUsingle(fractions(:,:,i));
    end
    time(1) = time(1) + toc;
    
    for j = i:frac+1
    %for j = 1
         tic;
         if j == frac+1
             %fracpieceB = remainfraction;
             fracpieceB = GPUsingle(remainfraction);
         else
             %fracpieceB = fractions(:,:,j);   
             fracpieceB = GPUsingle(fractions(:,:,j));
         end
         time(1) = time(1) + toc;
         tic;
         eta_matrix_piece = GPUsingle(zeros(length(fracpieceA(:,1)),length(fracpieceB(:,1))));
         time(2) = time(2) + toc;
         %eta_matrix_piece = zeros(length(fracpieceA(:,1)),length(fracpieceB(:,1)));
         for p = 1:length(fracpieceA(:,1))
                %
                % mean correlation value over all locations in both images
                fracpieceAmat = GPUsingle(zeros(length(fracpieceB(:,1)),length(fracpieceB(1,:))));
                %fracpieceAmat = zeros(length(fracpieceB(:,1)),length(fracpieceB(1,:)));
                for t = 1:length(fracpieceB(:,1))
                    fracpieceAmat(t,:) = fracpieceA(p,:);
                end
                

                tic;
                Mgrand  = (mean(fracpieceA(p,:),2) + mean(fracpieceB,2))/2;
                for s = 1:length(Mgrand)
                    Mgrandall(s,1:length(fracpieceA(1,:))) = Mgrand(s);
                end
                Mgrandall = GPUsingle(Mgrandall);
                time(5) = time(5) + toc;
                
                tic;
                %
                % mean value matrix for each location in the 2 images
                Mwithin = (fracpieceAmat+fracpieceB)/2;
                SSwithin = sum((fracpieceAmat-Mwithin).^2,2) + sum((fracpieceB-Mwithin).^2,2);
                SStot    = sum((fracpieceAmat-Mgrandall).^2,2) + sum((fracpieceB-Mgrandall).^2,2);
                SStotal    = SStot.^-1;
                
                %
                % N.B. SStot = SSwithin + SSbetween so eta can also be written as SSbetween/SStot
                eta_matrix_piece(p,:) = (1 - SSwithin.*SStotal)';
                clear Mgrandall Mwithin SSwithin SStot
                time(3) = time(3) + toc;
         end
         
         
         tic
        eta_matrix((i-1)*fracsize+1:(i-1)*fracsize+length(eta_matrix_piece(:,1)),(j-1)*fracsize+1:(j-1)*fracsize+length(eta_matrix_piece(1,:))) = eta_matrix_piece;
        eta_matrix((j-1)*fracsize+1:(j-1)*fracsize+length(eta_matrix_piece(1,:)),(i-1)*fracsize+1:(i-1)*fracsize+length(eta_matrix_piece(:,1))) = eta_matrix_piece';
        time(2) = time(2) + toc;
        tic;
        clear fracpieceB eta_matrix_piece
        time(4) = time(4) + toc;
    end
    tic
    clear fracpieceA
   time(4) = time(4) + toc;
   
end
time
end
