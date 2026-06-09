function [Rho] = findOptRho(COVS,MaxRho)

    meanCOV=mean(COVS,3);
    A = cov2pcorr(meanCOV,0); %cov, L2 Norm
    At = A.';
    m  = (1:size(At,1)).' >= (1:size(At,2));
    meanpcorr = At(m);
    
    lowguess = 0;
    highguess = MaxRho;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    vals = mycost(points, COVS, meanpcorr); %more arguments go here
    precision = 0.001;
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            vals(2) = mycost(points(2), COVS, meanpcorr); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            vals(3) = mycost(points(3), COVS, meanpcorr); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        Rho = points(2);
    else
        Rho = points(3);
    end
end

function cost = mycost(points, COVS, meanpcorr)
    for index = 1:length(points)
        Rho = points(index);
        
        for s=1:size(COVS,3)
            A=cov2pcorr(COVS(:,:,s),Rho); %cov, L2 Norm
            At = A.';
            m  = (1:size(At,1)).' >= (1:size(At,2));
            pcorr = At(m);
            R(s) = atanh(corr(meanpcorr,pcorr));
        end
                
        cost(index) = 1-mean(R);
        
        disp(['1-cost ' num2str(mean(R)) ', Rho ' num2str(Rho)]);
    end
end


