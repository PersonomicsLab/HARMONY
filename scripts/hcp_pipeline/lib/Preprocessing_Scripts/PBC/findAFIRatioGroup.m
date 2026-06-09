function [slope intercept] = findAFIRatioGroup(myelin,transmit,template)
    lowguess = -1;
    highguess = 5;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    vals = mycost(points, myelin, transmit, template); %more arguments go here
    precision = 0.001;
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            vals(2) = mycost(points(2), myelin, transmit, template); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            vals(3) = mycost(points(3), myelin, transmit, template); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        slope = points(2);
    else
        slope = points(3);
    end
    intercept = 1 - slope;
end

function cost = mycost(points, myelin, transmit, template)
    for index = 1:length(points)
        slope = points(index);
        intercept = 1 - slope;
        
        corrmyelin = myelin ./ (transmit * slope + intercept);

        TemplateReference=median(template(round(transmit,1)==1));
        SubjectReference=median(corrmyelin(round(transmit,1)==1));
        Ratio=SubjectReference./TemplateReference;
        
        cost(index) = sum(abs((mean(corrmyelin./Ratio, 2) - template)./template));
        
        %CorrMyelinMaps.cdata=MyelinMaps.cdata./(SAFI.cdata*i+j);
        %MEANDIFF(c,cc)=mean(mean(CorrMyelinMaps.cdata))-mean(mean(MyelinMaps.cdata));
        %COST(c,cc)=mean((mean(leftdata,2)-mean(rightdata,2)).^2)+abs(MEANDIFF(c,cc));
        
        %corrleftdata = leftdata ./ (leftSAFI * slope + intercept);
        %corrrightdata = rightdata ./ (rightSAFI * slope + intercept);
        %cost(index) = mean((mean(corrleftdata, 2) - mean(corrrightdata, 2)) .^ 2);
        %cost(index) = sum(abs(1-(mean(corrleftdata, 2)./mean(corrrightdata, 2))));
        %cost(index) = sum(abs((mean(corrleftdata, 2) - mean(corrrightdata, 2))./((mean(corrleftdata, 2) + mean(corrrightdata, 2))/2)));
        %cost(index) = sum(sum(abs((corrleftdata - corrrightdata)./((corrleftdata + corrrightdata)/2)),'omitnan'),'omitnan');
        
        %Correlation or eta^2-based doesn't work as well
        %Part1=abs((corrleftdata - corrrightdata)./((corrleftdata + corrrightdata)/2)); Part1(isnan(Part1))=0;
        %Part2=abs((leftSAFI - rightSAFI)./((leftSAFI + rightSAFI)/2)); Part2(isnan(Part2))=0;
        %cost(index) = abs(corr(Part1(:),Part2(:)));        
        %Part1=abs((mean(corrleftdata,2) - mean(corrrightdata,2))./((mean(corrleftdata,2) + mean(corrrightdata,2))/2)); Part1(isnan(Part1))=0;
        %Part2=abs((mean(leftSAFI,2) - mean(rightSAFI,2))./((mean(leftSAFI,2) + mean(rightSAFI,2))/2)); Part2(isnan(Part2))=0;
        %cost(index) = abs((eta_calc_pair(Part1,Part2)-0.5)*2);
        %cost(index) = abs(corr(Part1(:),Part2(:)));

        %cost(index) = mean(mean((corrleftdata - corrrightdata) .^ 2)); %Doesn't work as well for AFI
        
        disp(['slope ' num2str(slope) ', inter ' num2str(intercept) ' value: ' num2str(cost(index))]);
    end
end

%{
function [slope intercept] = findAFIRatio(leftdata, rightdata, leftSAFI, rightSAFI)
    lowguess = 0.01;
    highguess = 100;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    vals = mycost(points, leftdata, rightdata, leftSAFI, rightSAFI); %more arguments go here
    precision = 0.01;
    while points(4) - points(1) > precision
        disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            vals(2) = mycost(points(2), leftdata, rightdata, leftSAFI, rightSAFI); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            vals(3) = mycost(points(3), leftdata, rightdata, leftSAFI, rightSAFI); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        ratio = points(2);
    else
        ratio = points(3);
    end
    intercept = 1 / (ratio + 1);
    slope = 1 - intercept;
end

function cost = mycost(points, leftdata, rightdata, leftSAFI, rightSAFI)
    for index = 1:length(points)
        intercept = 1 / (points(index) + 1);
        slope = 1 - intercept;
        
        %CorrMyelinMaps.cdata=MyelinMaps.cdata./(SAFI.cdata*i+j);
        %MEANDIFF(c,cc)=mean(mean(CorrMyelinMaps.cdata))-mean(mean(MyelinMaps.cdata));
        %COST(c,cc)=mean((mean(leftdata,2)-mean(rightdata,2)).^2)+abs(MEANDIFF(c,cc));
        
        corrleftdata = leftdata ./ (leftSAFI * slope + intercept);
        corrrightdata = rightdata ./ (rightSAFI * slope + intercept);
        cost(index) = mean((mean(corrleftdata, 2) - mean(corrrightdata, 2)) .^ 2);
        
        disp(['slope ' num2str(slope) ', inter ' num2str(intercept) ' value: ' num2str(cost(index))]);
    end
end
%}

