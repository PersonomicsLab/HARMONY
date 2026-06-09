function eta_matrix=eta_calc_part(input_matrix)

m=size(input_matrix,2);
zmap=input_matrix;

% calculate the eta
eta_matrix=zeros(m,'single');
for i=11584
    i
    for j=1:5792
        j
        %
        % mean correlation value over all locations in both images
        Mgrand  = (mean(zmap(:,i)) + mean(zmap(:,j)))/2;
        %
        % mean value matrix for each location in the 2 images
        Mwithin = (zmap(:,i)+zmap(:,j))/2;
        SSwithin = sum((zmap(:,i)-Mwithin).^2) + sum((zmap(:,j)-Mwithin).^2);
        SStot    = sum((zmap(:,i)-Mgrand ).^2) + sum((zmap(:,j)-Mgrand ).^2);
        %
        % N.B. SStot = SSwithin + SSbetween so eta can also be written as SSbetween/SStot
        eta_matrix(i,j) = 1 - SSwithin/SStot;
        eta_matrix(j,i)=eta_matrix(i,j);
    end
    eta_matrix(i,i)=1;
end
eta_matrix(m,m)=1;
end