function [midpoint slope intercept] = findPseudoTransmitRatioLR(leftdata, rightdata, leftSAFI, rightSAFI, mask)

    lowguess = prctile([leftSAFI ; rightSAFI],5)
    highguess = prctile([leftSAFI ; rightSAFI],95)
    %tolerance = (highguess-lowguess)/10; %aka "range in the manuscript"
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    %points = [lowguess:0.01:highguess];
    for i = 1:length(points)
        [vals(i) slope intercept] = ReferenceValueOptimze(points(i), leftdata, rightdata, leftSAFI, rightSAFI, mask); %more arguments go here
    end
    precision = 0.001;
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            [vals(2) slope intercept] = ReferenceValueOptimze(points(2), leftdata, rightdata, leftSAFI, rightSAFI, mask); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            [vals(3) slope intercept] = ReferenceValueOptimze(points(3), leftdata, rightdata, leftSAFI, rightSAFI, mask); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        midpoint = points(2);
    else
        midpoint = points(3);
    end

end

function [cost slope intercept] = ReferenceValueOptimze(midpoint,leftdata, rightdata, leftSAFI, rightSAFI, mask)
    leftSAFI=leftSAFI./midpoint;
    rightSAFI=rightSAFI./midpoint;
    lowguess = -1;
    highguess = 5;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    vals = mycost(points, leftdata, rightdata, leftSAFI, rightSAFI, mask); %more arguments go here
    precision = 0.001;
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            vals(2) = mycost(points(2), leftdata, rightdata, leftSAFI, rightSAFI, mask); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            vals(3) = mycost(points(3), leftdata, rightdata, leftSAFI, rightSAFI, mask); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        slope = points(2);
        cost = vals(2);
    else
        slope = points(3);
        cost = vals(3);
    end
    intercept = 1 - slope;
    disp(['midpoint ' num2str(midpoint)]);
end

function cost = mycost(points, leftdata, rightdata, leftSAFI, rightSAFI, mask)
    for index = 1:length(points)
        slope = points(index);
        intercept = 1 - slope;
        
        
        corrleftdata = leftdata ./ (leftSAFI * slope + intercept);
        corrrightdata = rightdata ./ (rightSAFI * slope + intercept);

        %cost(index) = sum(abs((mean(corrleftdata(mask,:), 2) - mean(corrrightdata(mask,:), 2))./((mean(corrleftdata(mask,:), 2) + mean(corrrightdata(mask,:), 2))/2)));
        cost(index) = sum(abs((mean(corrleftdata(mask,:), 2) - mean(corrrightdata(mask,:), 2))./((mean(corrleftdata(mask,:), 2) + mean(corrrightdata(mask,:), 2))/2))) + abs(mean([corrleftdata(mask,:)+corrrightdata(mask,:)]-[leftdata(mask,:)+rightdata(mask,:)]));
        
        disp(['slope ' num2str(slope) ', inter ' num2str(intercept) ' value: ' num2str(cost(index))]);
    end
end

