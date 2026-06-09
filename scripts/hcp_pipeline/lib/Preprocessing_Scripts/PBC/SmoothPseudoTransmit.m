function [smooth slope thresh PseudoTransmitReference val Flag] = SmoothPseudoTransmit(SmoothedMyelin,ReceiveCorrection,RawPseudoTransmit,LeftSurface,RightSurface,ThreshLower,ThreshUpper,SmoothLower,SmoothUpper,L_ROI,R_ROI,Output,wbcommand,OutlierSmoothing,Dilation,GroupMean,Template,PseudoTransmitReferenceValue)
      

    SMyelinMaps=ciftiopen(SmoothedMyelin,wbcommand); %Load Smoothed Myelin
    [leftdata leftroi] = cifti_struct_dense_extract_surface_data(SMyelinMaps, 'CORTEX_LEFT');
    [rightdata rightroi] = cifti_struct_dense_extract_surface_data(SMyelinMaps, 'CORTEX_RIGHT');
    ReceiveCorrection=ciftiopen(ReceiveCorrection,wbcommand); 
    SMyelinMaps=SMyelinMaps.cdata./ReceiveCorrection.cdata;
    bothroi = leftroi & rightroi;
    Template=ciftiopen(Template,wbcommand);
    Template=Template.cdata;
    GroupMean=ciftiopen(GroupMean,wbcommand);
    GroupMean=GroupMean.cdata;
    Template=Template./mean(Template).*mean(GroupMean);

    tmpname = tempname;

    
    unix([wbcommand ' -volume-to-surface-mapping ' RawPseudoTransmit ' ' strrep(LeftSurface,'SURFACE','midthickness') ' ' tmpname 'L.func.gii -ribbon-constrained ' strrep(LeftSurface,'SURFACE','white') ' ' strrep(LeftSurface,'SURFACE','pial') ' -volume-roi ' L_ROI]);
    unix([wbcommand ' -volume-to-surface-mapping ' RawPseudoTransmit ' ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname 'R.func.gii -ribbon-constrained ' strrep(RightSurface,'SURFACE','white') ' ' strrep(RightSurface,'SURFACE','pial') ' -volume-roi ' R_ROI]);
    unix([wbcommand ' -cifti-create-dense-from-template ' SmoothedMyelin ' ' tmpname '.dscalar.nii -metric CORTEX_LEFT ' tmpname 'L.func.gii -metric CORTEX_RIGHT ' tmpname 'R.func.gii']);
    unix([wbcommand ' -cifti-dilate ' tmpname '.dscalar.nii COLUMN 5 5 ' tmpname '.dscalar.nii -nearest -left-surface ' strrep(LeftSurface,'SURFACE','midthickness') ' -right-surface ' strrep(RightSurface,'SURFACE','midthickness')]);

    RawPT=ciftiopen([tmpname '.dscalar.nii'],wbcommand); %B1Tx without smoothing
    fracUnder = sum(RawPT.cdata(:) < ThreshLower) / prod(size(RawPT.cdata)); 
    RawPT.cdata=RawPT.cdata/PseudoTransmitReferenceValue;
    fracOver = (sum(RawPT.cdata(:) > 1) / prod(size(RawPT.cdata)))+fracUnder; %store how many are beyond the ideal threshold
    unix(['rm ' tmpname 'L.func.gii ' tmpname 'R.func.gii ' tmpname '.dscalar.nii']);

    [val thresh smooth slope correctionfac] = ThreshOptimize(ThreshLower, ThreshUpper, SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, 'T',OutlierSmoothing,Dilation,PseudoTransmitReferenceValue,fracOver);
    Flag=1;
    
%    if smooth>(SmoothUpper-0.1) || smooth<(SmoothLower+0.1)
%        [val thresh smooth correctionfac slope ] = ThreshOptimize(ThreshLower, ThreshUpper, SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, 'LR',OutlierSmoothing,Dilation,PseudoTransmitReferenceValue,fracOver);        
%        Flag=2;
%    end
    
    dlmwrite(Output,[thresh smooth correctionfac slope val Flag],',');
end

function [val thresh smooth slope correctionfac] = ThreshOptimize(ThreshLower, ThreshUpper, SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, OutlierSmoothing, Dilation,PseudoTransmitReferenceValue,fracOver) 

    lowguess = ThreshLower;
    highguess = ThreshUpper;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    for i = 1:length(points)
        [vals(i) smooth(i) slope(i) correctionfac(i)] = SmoothOptimize(points(i), SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, OutlierSmoothing, Dilation,PseudoTransmitReferenceValue,fracOver); %more arguments go here
    end
    precision = 0.01; 
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            [vals(2) smooth(2) slope(2) correctionfac(2)] = SmoothOptimize(points(2), SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, OutlierSmoothing, Dilation,PseudoTransmitReferenceValue,fracOver); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            [vals(3) smooth(3) slope(3) correctionfac(3)] = SmoothOptimize(points(3), SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, OutlierSmoothing, Dilation,PseudoTransmitReferenceValue,fracOver); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        thresh = points(2);
        smooth = smooth(2);
        val = vals(2);
        slope = slope(2);
        correctionfac = correctionfac(2);
    else
        thresh = points(3);
        smooth = smooth(3);
        val = vals(3);
        slope = slope(3);
        correctionfac = correctionfac(3);
    end
    
end


function [val smooth slope correctionfac] = SmoothOptimize(thresh, SmoothLower, SmoothUpper, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, OutlierSmoothing, Dilation,PseudoTransmitReferenceValue,fracOver) 

     PseudoTransmitThreshold = thresh;
        
     tmpname = tempname;

     %unix([wbcommand ' -volume-math "(((Var>' num2str(PseudoTransmitThreshold) ')*Var)/' num2str(PseudoTransmitReference) ')*50" ' tmpname '.nii.gz -var Var ' RawPseudoTransmit]);       
     %unix([wbcommand ' -volume-math "((Var>' num2str(PseudoTransmitThreshold) ')*Var)" ' tmpname '.nii.gz -var Var ' RawPseudoTransmit]);       

     %unix(['fslmaths ' RawPseudoTransmit ' -thr ' num2str(PseudoTransmitThreshold) ' -ero ' tmpname '.nii.gz']);
     unix(['fslmaths ' RawPseudoTransmit ' -thr ' num2str(PseudoTransmitThreshold) ' ' tmpname '.nii.gz']);
     unix([wbcommand ' -volume-remove-islands ' tmpname '.nii.gz ' tmpname 'BV.nii.gz']);
     unix(['fslmaths ' tmpname '.nii.gz -mas ' tmpname 'BV.nii.gz ' tmpname '.nii.gz']);
    
     unix([wbcommand ' -volume-smoothing ' tmpname '.nii.gz ' num2str(OutlierSmoothing) ' ' tmpname 'M.nii.gz -roi ' tmpname '.nii.gz -fwhm']);
     unix([wbcommand ' -volume-math "(Data-Mean)" ' tmpname 'S.nii.gz -var Data ' tmpname '.nii.gz -var Mean ' tmpname 'M.nii.gz']);
     unix([wbcommand ' -volume-math "(abs(Data-Mean)/$(fslstats ' tmpname 'S.nii.gz -S))>2" ' tmpname 'BV.nii.gz -var Data ' tmpname '.nii.gz -var Mean ' tmpname 'M.nii.gz']);
     unix([wbcommand ' -volume-math "(! Bad)*Data" ' tmpname '.nii.gz -var Data ' tmpname '.nii.gz -var Bad ' tmpname 'BV.nii.gz']);
     
     unix([wbcommand ' -volume-math "((ROI>0)&&(Data==0))" ' tmpname 'L.nii.gz -var ROI ' L_ROI ' -var Data ' tmpname '.nii.gz']);
     unix([wbcommand ' -volume-math "((ROI>0)&&(Data==0))" ' tmpname 'R.nii.gz -var ROI ' R_ROI ' -var Data ' tmpname '.nii.gz']);
     
     unix([wbcommand ' -volume-dilate ' tmpname '.nii.gz ' num2str(Dilation) ' WEIGHTED ' tmpname 'L.nii.gz -grad-extrapolate -exponent 2 -data-roi ' L_ROI ' -bad-voxel-roi ' tmpname 'L.nii.gz']);
     unix([wbcommand ' -volume-dilate ' tmpname '.nii.gz ' num2str(Dilation) ' WEIGHTED ' tmpname 'R.nii.gz -grad-extrapolate -exponent 2 -data-roi ' R_ROI ' -bad-voxel-roi ' tmpname 'R.nii.gz']);

    lowguess = SmoothLower;
    highguess = SmoothUpper;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    for i=1:length(points)
        [vals(i) slope(i) correctionfac(i)] = mycost(points(i), thresh, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, tmpname,PseudoTransmitReferenceValue,fracOver); %more arguments go here
    end
    precision = 0.1; 
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            [vals(2) slope(2) correctionfac(2)] = mycost(points(2), thresh, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, tmpname,PseudoTransmitReferenceValue,fracOver); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            [vals(3) slope(3) correctionfac(3)] = mycost(points(3), thresh, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, tmpname,PseudoTransmitReferenceValue,fracOver); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        smooth = points(2);
        val = vals(2);
        slope = slope(2);
        correctionfac = correctionfac(2);
    else
        smooth = points(3);
        val = vals(3);
        slope = slope(3);
        correctionfac = correctionfac(3);
    end
    
    unix(['rm ' tmpname '.nii.gz ' tmpname 'BV.nii.gz ' tmpname 'M.nii.gz ' tmpname 'S.nii.gz ' tmpname 'L.nii.gz ' tmpname 'R.nii.gz']);
    
end

function [cost slope correctionfac] = mycost(smooth, thresh, SmoothedMyelin, RawPseudoTransmit, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, wbcommand, type, tmpname,PseudoTransmitReferenceValue,fracOver)
    
        smooth = smooth;
        
        unix([wbcommand ' -volume-smoothing ' tmpname 'L.nii.gz ' num2str(smooth) ' ' tmpname 'LL.nii.gz -fwhm -roi ' L_ROI ' -fix-zeros']); %Smooth data
        unix([wbcommand ' -volume-smoothing ' tmpname 'R.nii.gz ' num2str(smooth) ' ' tmpname 'RR.nii.gz -fwhm -roi ' R_ROI ' -fix-zeros']); %Smooth data
        unix([wbcommand ' -volume-math "LEFT+RIGHT" ' tmpname '.nii.gz -var LEFT ' tmpname 'LL.nii.gz -var RIGHT ' tmpname 'RR.nii.gz']);
        unix([wbcommand ' -volume-to-surface-mapping ' tmpname '.nii.gz ' strrep(LeftSurface,'SURFACE','midthickness') ' ' tmpname 'L.func.gii -ribbon-constrained ' strrep(LeftSurface,'SURFACE','white') ' ' strrep(LeftSurface,'SURFACE','pial') ' -volume-roi ' L_ROI]);
        unix([wbcommand ' -volume-to-surface-mapping ' tmpname '.nii.gz ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname 'R.func.gii -ribbon-constrained ' strrep(RightSurface,'SURFACE','white') ' ' strrep(RightSurface,'SURFACE','pial') ' -volume-roi ' R_ROI]);
        unix([wbcommand ' -cifti-create-dense-from-template ' SmoothedMyelin ' ' tmpname '.dscalar.nii -metric CORTEX_LEFT ' tmpname 'L.func.gii -metric CORTEX_RIGHT ' tmpname 'R.func.gii']);
        unix([wbcommand ' -cifti-dilate ' tmpname '.dscalar.nii COLUMN 10 10 ' tmpname '.dscalar.nii -nearest -left-surface ' strrep(LeftSurface,'SURFACE','midthickness') ' -right-surface ' strrep(RightSurface,'SURFACE','midthickness')]);

        SPseudoTransmit=ciftiopen([tmpname '.dscalar.nii'],wbcommand);
        PseudoTransmitReference=PseudoTransmitReferenceValue;

        SPseudoTransmit.cdata=SPseudoTransmit.cdata./PseudoTransmitReference;
        
        %adjustment for smoothing changing the mean B1Tx
        [~, sortperm] = sort(SPseudoTransmit.cdata, 'descend');
        fixindex = sortperm(round(fracOver * length(SPseudoTransmit.cdata))); %make this index work out to be "800"
        correctionfac = 1 / SPseudoTransmit.cdata(fixindex);
        desiredsanity = sum(correctionfac.*SPseudoTransmit.cdata > 1) / prod(size(SPseudoTransmit.cdata));
        SPseudoTransmit.cdata=correctionfac.*SPseudoTransmit.cdata;
        DIFF=desiredsanity-fracOver

        
        
        %[PseudoTransmitReference] = findFlipAngleGroup(SMyelinMaps,SPseudoTransmit.cdata,Template);
        
        %SPseudoTransmit.cdata=(SPseudoTransmit.cdata./PseudoTransmitReference*50)/50;
                
        unix(['rm ' tmpname 'LL.nii.gz ' tmpname 'RR.nii.gz ' tmpname 'L.func.gii ' tmpname 'R.func.gii ' tmpname '.dscalar.nii']); %tmpname '.nii.gz '

        leftSPseudoTransmit = cifti_struct_dense_extract_surface_data(SPseudoTransmit, 'CORTEX_LEFT');
        rightSPseudoTransmit = cifti_struct_dense_extract_surface_data(SPseudoTransmit, 'CORTEX_RIGHT');
        
        switch type
        
        case 'LR'
        
        [slope intercept] = findAFIRatioLR(leftdata(bothroi), rightdata(bothroi), leftSPseudoTransmit(bothroi), rightSPseudoTransmit(bothroi));
        corrleftdata = leftdata ./ (leftSPseudoTransmit * slope + intercept);
        corrrightdata = rightdata ./ (rightSPseudoTransmit * slope + intercept);
        cost = sum(abs((corrleftdata(bothroi) - corrrightdata(bothroi))./((corrleftdata(bothroi) + corrrightdata(bothroi))/2)));

        %disp(['LR: thresh ' num2str(thresh) ' smooth ' num2str(smooth) ' referencevalue ' num2str(PseudoTransmitReference) ' slope ' num2str(slope) ' inter ' num2str(intercept) ' value ' num2str(cost)]);
        disp(['LR: thresh ' num2str(thresh) ' smooth ' num2str(smooth) ' cf ' num2str(correctionfac) ' slope ' num2str(slope) ' inter ' num2str(intercept) ' value ' num2str(cost)]); 

        case 'T'

        SPseudoTransmit=SPseudoTransmit.cdata;
        
        [slope intercept] = findAFIRatioGroup(SMyelinMaps,SPseudoTransmit,Template);
        
        corrmyelin = SMyelinMaps ./ (SPseudoTransmit * slope + intercept);

        TemplateReference=median(Template(round(SPseudoTransmit,1)==1));
        SubjectReference=median(corrmyelin(round(SPseudoTransmit,1)==1));
        Ratio=SubjectReference./TemplateReference;
        cost = sum(abs((mean(corrmyelin./Ratio, 2) - Template)./Template));

        %disp(['T: thresh ' num2str(thresh) ' smooth ' num2str(smooth) ' referencevalue ' num2str(PseudoTransmitReference) ' slope ' num2str(slope) ' inter ' num2str(intercept) ' value ' num2str(cost)]);
        disp(['T: thresh ' num2str(thresh) ' smooth ' num2str(smooth) ' cf ' num2str(correctionfac) ' slope ' num2str(slope) ' inter ' num2str(intercept) ' value ' num2str(cost)]);
        
        end
end


