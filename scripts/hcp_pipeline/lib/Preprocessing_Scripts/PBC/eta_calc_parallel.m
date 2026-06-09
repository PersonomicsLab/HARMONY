function eta_matrix=eta_calc_parallel(input_matrix)

m=size(input_matrix,2);
zmap=input_matrix;

% calculate the eta
eta_matrix=zeros(m,'single');
eta_matrix(eye(m)==1)=1;
meanzmap=mean(zmap);
parfor i=1:m-1
    i
    etatemp=eta_matrix(i,:);
    for j=i+1:m %j on i dependency seems to break things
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
        %eta_matrix(i,j) = 1 - SSwithin/SStot;
        etatemp(j) = 1 - SSwithin/SStot;
        %eta_matrix(j,i)=eta_matrix(i,j);
    end
    eta_matrix(i,:)=etatemp;
    %eta_matrix(i,i)=1;
end
%eta_matrix(m,m)=1;
eta_matrix=etasym(eta_matrix);
function eta_matrix = etasym(eta_matrix)
         for a=1:size(eta_matrix,2)-1
             for b=a+1:size(eta_matrix,2)
                 eta_matrix(b,a)=eta_matrix(a,b);
             end
         end
     end
end
