function eta_matrix=eta_calc(input_matrix)

m=size(input_matrix,2);
zmap=input_matrix;
negzmap=input_matrix*-1;

% calculate the eta
eta_matrix=zeros(m,'single');
meanzmap=mean(zmap);
negmeanzmap=mean(negzmap);
for i=1:m-1
    %i
    for j=i+1:m
        %
        % mean correlation value over all locations in both images
        Mgrand  = (meanzmap(i) + meanzmap(j))/2;
        %
        % mean value matrix for each location in the 2 images
        Mwithin = (zmap(:,i)+zmap(:,j))/2;
        SSwithin = sum((zmap(:,i)-Mwithin).^2) + sum((zmap(:,j)-Mwithin).^2);
        SStot    = sum((zmap(:,i)-Mgrand ).^2) + sum((zmap(:,j)-Mgrand ).^2);
        %
        % N.B. SStot = SSwithin + SSbetween so eta can also be written as SSbetween/SStot
        eta_matrix(i,j) = 1 - SSwithin/SStot;
        
        %
        % mean correlation value over all locations in both images
        Mgrand  = (meanzmap(i) + negmeanzmap(j))/2;
        %
        % mean value matrix for each location in the 2 images
        Mwithin = (zmap(:,i)+negzmap(:,j))/2;
        SSwithin = sum((zmap(:,i)-Mwithin).^2) + sum((negzmap(:,j)-Mwithin).^2);
        SStot    = sum((zmap(:,i)-Mgrand ).^2) + sum((negzmap(:,j)-Mgrand ).^2);
        %
        % N.B. SStot = SSwithin + SSbetween so eta can also be written as SSbetween/SStot
        if (1 - SSwithin/SStot) > eta_matrix(i,j)
            eta_matrix(i,j) = (1 - SSwithin/SStot);
        end
       
        eta_matrix(j,i)=eta_matrix(i,j);
    end
    eta_matrix(i,i)=1;
end
eta_matrix(m,m)=1;
end
