function [midpoint] = findFlipAngleGroup(myelin,transmit,template)
    
    lowguess = prctile(transmit,5);
    highguess = prctile(transmit,95);
    tolerance = (highguess-lowguess)/10; %aka "range in the manuscript"
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    %points = [lowguess:0.01:highguess];
    vals = mycost(points, myelin, transmit, template, tolerance); %more arguments go here
    precision = 0.001;
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            vals(2) = mycost(points(2), myelin, transmit, template, tolerance); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            vals(3) = mycost(points(3), myelin, transmit, template, tolerance); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        midpoint = points(2);
    else
        midpoint = points(3);
    end
%figure; plot(points,vals);
end

function cost = mycost(points, myelin, transmit, template, tolerance)
    for index = 1:length(points)

        midpoint=points(index);
        
        mask=(transmit>(midpoint-tolerance))&(transmit<(midpoint+tolerance));
        
        %Critical bug, mask currently only selects the first myelin map if multiple are provided
        %cost(index)=1-corr(template(mask),myelin(mask)); 
        cost(index)=1-(eta_calc_pair(template(mask),myelin(mask))-0.5)*2;
        
        disp(['midpoint ' num2str(midpoint) ' value: ' num2str(cost(index))]);
    end
end

