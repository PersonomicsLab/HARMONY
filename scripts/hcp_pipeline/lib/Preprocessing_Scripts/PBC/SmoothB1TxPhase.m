function SmoothB1TxPhase(SmoothedMyelin,ReceiveCorrection,B1Tx_phase,LeftSurface,RightSurface,SmoothLower,SmoothUpper,L_ROI,R_ROI,Output,wbcommand,Template)

       
    tmpname = tempname;
    
    SMyelinMaps=ciftiopen(SmoothedMyelin,wbcommand); %Load Smoothed Myelin
    [leftdata leftroi] = cifti_struct_dense_extract_surface_data(SMyelinMaps, 'CORTEX_LEFT');
    [rightdata rightroi] = cifti_struct_dense_extract_surface_data(SMyelinMaps, 'CORTEX_RIGHT');
    ReceiveCorrection=ciftiopen(ReceiveCorrection,wbcommand); 
    SMyelinMaps=SMyelinMaps.cdata./ReceiveCorrection.cdata;
    bothroi = leftroi & rightroi;
    Template=ciftiopen(Template,wbcommand);
    Template=Template.cdata;

    unix([wbcommand ' -volume-to-surface-mapping ' B1Tx_phase ' ' strrep(LeftSurface,'SURFACE','midthickness') ' ' tmpname 'L.func.gii -ribbon-constrained ' strrep(LeftSurface,'SURFACE','white') ' ' strrep(LeftSurface,'SURFACE','pial') ' -volume-roi ' L_ROI]);
    unix([wbcommand ' -volume-to-surface-mapping ' B1Tx_phase ' ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname 'R.func.gii -ribbon-constrained ' strrep(RightSurface,'SURFACE','white') ' ' strrep(RightSurface,'SURFACE','pial') ' -volume-roi ' R_ROI]);
    unix([wbcommand ' -cifti-create-dense-from-template ' SmoothedMyelin ' ' tmpname '.dscalar.nii -metric CORTEX_LEFT ' tmpname 'L.func.gii -metric CORTEX_RIGHT ' tmpname 'R.func.gii']);
    unix([wbcommand ' -cifti-dilate ' tmpname '.dscalar.nii COLUMN 5 5 ' tmpname '.dscalar.nii -nearest -left-surface ' strrep(LeftSurface,'SURFACE','midthickness') ' -right-surface ' strrep(RightSurface,'SURFACE','midthickness')]);

    B1Tx=ciftiopen([tmpname '.dscalar.nii'],wbcommand); %B1Tx without smoothing
    B1Tx.cdata=B1Tx.cdata/800;
    fracOver = sum(B1Tx.cdata(:) > 1) / prod(size(B1Tx.cdata)); %store how many are beyond the ideal threshold
    B1TxMEAN=mean(B1Tx.cdata);
    unix(['rm ' tmpname 'L.func.gii ' tmpname 'R.func.gii ' tmpname '.dscalar.nii']);

    [smooth correctionfac slope val] = Optimize(SmoothLower, SmoothUpper, SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, 'T');
    Flag=1;
    
%    if smooth>(SmoothUpper-0.1) || smooth<(SmoothLower+0.1)
%        [smooth correctionfac slope val] = Optimize(SmoothLower, SmoothUpper, SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, 'LR');        
%        Flag=2;
%    end
    
    dlmwrite(Output,[smooth correctionfac slope val Flag],',');
end

function [smooth correctionfac slope val] = Optimize(SmoothLower, SmoothUpper, SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, type) 

    lowguess = SmoothLower;
    highguess = SmoothUpper;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    [vals correctionfac slope] = mycost(points, SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, type); %more arguments go here
    precision = 0.01; 
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            [vals(2) correctionfac(2) slope(2)] = mycost(points(2), SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, type); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            [vals(3) correctionfac(3) slope(3)] = mycost(points(3), SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, type); %more arguments go here
        end
    end
    if vals(2) < vals(3)
        smooth = points(2);
        val = vals(2);
        correctionfac = correctionfac(2);
        slope = slope(2);
    else
        smooth = points(3);
        val = vals(3);
        correctionfac = correctionfac(3);
        slope = slope(3);
    end
    
end

function [cost correctionfac slope] = mycost(points, SmoothedMyelin, B1Tx_phase, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, B1TxMEAN, fracOver, wbcommand, type)
    
    %tmpname = tempname;
    %unix([wbcommand ' -surface-to-surface-3d-distance ' strrep(LeftSurface,'SURFACE','midthickness') ' ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname '.shape.gii']);
    %gii=gifti([tmpname '.shape.gii']);
    %unix(['rm ' tmpname '.shape.gii']);
    
    %fwhm=60;
    %weights=exp(-(gii.cdata.^2 / (2 * (fwhm / 2 * sqrt (2 * log (2))) ^ 2)));
    %weights=weights(bothroi);

    for index = 1:length(points)
        smooth = points(index);
        
        tmpname = tempname;
        
        unix([wbcommand ' -volume-smoothing ' B1Tx_phase ' ' num2str(smooth) ' ' tmpname 'L.nii.gz -fwhm -roi ' L_ROI ' -fix-zeros']); %Smooth data
        unix([wbcommand ' -volume-smoothing ' B1Tx_phase ' ' num2str(smooth) ' ' tmpname 'R.nii.gz -fwhm -roi ' R_ROI ' -fix-zeros']); %Smooth data
        unix([wbcommand ' -volume-math "LEFT+RIGHT" ' tmpname '.nii.gz -var LEFT ' tmpname 'L.nii.gz -var RIGHT ' tmpname 'R.nii.gz']);
        unix([wbcommand ' -volume-to-surface-mapping ' tmpname '.nii.gz ' strrep(LeftSurface,'SURFACE','midthickness') ' ' tmpname 'L.func.gii -ribbon-constrained ' strrep(LeftSurface,'SURFACE','white') ' ' strrep(LeftSurface,'SURFACE','pial') ' -volume-roi ' L_ROI]);
        unix([wbcommand ' -volume-to-surface-mapping ' tmpname '.nii.gz ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname 'R.func.gii -ribbon-constrained ' strrep(RightSurface,'SURFACE','white') ' ' strrep(RightSurface,'SURFACE','pial') ' -volume-roi ' R_ROI]);
        unix([wbcommand ' -cifti-create-dense-from-template ' SmoothedMyelin ' ' tmpname '.dscalar.nii -metric CORTEX_LEFT ' tmpname 'L.func.gii -metric CORTEX_RIGHT ' tmpname 'R.func.gii']);
        unix([wbcommand ' -cifti-dilate ' tmpname '.dscalar.nii COLUMN 5 5 ' tmpname '.dscalar.nii -nearest -left-surface ' strrep(LeftSurface,'SURFACE','midthickness') ' -right-surface ' strrep(RightSurface,'SURFACE','midthickness')]);

        SB1Tx=ciftiopen([tmpname '.dscalar.nii'],wbcommand);
        SB1Tx.cdata=SB1Tx.cdata/800;
        
        %adjustment for smoothing changing the mean B1Tx
        [~, sortperm] = sort(SB1Tx.cdata, 'descend');
        fixindex = sortperm(round(fracOver * length(SB1Tx.cdata))); %make this index work out to be "800"
        correctionfac(index)= 1 / SB1Tx.cdata(fixindex);
        desiredsanity = sum(correctionfac(index).*SB1Tx.cdata > 1) / prod(size(SB1Tx.cdata));
        SB1Tx.cdata=correctionfac(index).*SB1Tx.cdata;
        DIFF=desiredsanity-fracOver
        %SB1TxMEAN=mean(SB1Tx.cdata);
        
        %SB1Tx.cdata=SB1Tx.cdata./(SB1TxMEAN./B1TxMEAN);
        unix(['rm ' tmpname '.nii.gz ' tmpname 'L.nii.gz ' tmpname 'R.nii.gz ' tmpname 'L.func.gii ' tmpname 'R.func.gii ' tmpname '.dscalar.nii']);

        leftSB1Tx = cifti_struct_dense_extract_surface_data(SB1Tx, 'CORTEX_LEFT');
        rightSB1Tx = cifti_struct_dense_extract_surface_data(SB1Tx, 'CORTEX_RIGHT');
        
        switch type
        
        case 'LR'
        

        [slope(index) intercept] = findAFIRatioLR(leftdata(bothroi), rightdata(bothroi), leftSB1Tx(bothroi), rightSB1Tx(bothroi));
        corrleftdata = leftdata ./ (leftSB1Tx * slope(index) + intercept);
        corrrightdata = rightdata ./ (rightSB1Tx * slope(index) + intercept);
        cost(index) = sum(abs((corrleftdata(bothroi) - corrrightdata(bothroi))./((corrleftdata(bothroi) + corrrightdata(bothroi))/2)));
 

        %Part1=(leftdata(bothroi,1)-rightdata(bothroi,1))./((leftdata(bothroi,1)+rightdata(bothroi,1))/2); Part1(isnan(Part1))=0;
        %Part2=(leftSB1Tx(bothroi,1)-rightSB1Tx(bothroi,1))./((leftSB1Tx(bothroi,1)+rightSB1Tx(bothroi,1))/2); Part2(isnan(Part2))=0;
        %cost(index)=1-corr(Part1,Part2);
        %cost(index)=1-(eta_calc_pair(Part1,Part2)-0.5)*2;
        %cost(index)=1-(eta_calc_pair(Part1.*weights,Part2.*weights)-0.5)*2;
        
        Ratio=1;

        disp(['LR: smooth ' num2str(smooth) ' ratio ' num2str(Ratio) ' slope ' num2str(slope(index)) ' inter ' num2str(intercept) ' value ' num2str(cost(index))]);
       
        case 'T'

        SB1Tx=SB1Tx.cdata;
        
        [slope(index) intercept] = findAFIRatioGroup(SMyelinMaps,SB1Tx,Template);
        
        corrmyelin = SMyelinMaps ./ (SB1Tx * slope(index) + intercept);

        TemplateReference=median(Template(round(SB1Tx,1)==1));
        SubjectReference=median(corrmyelin(round(SB1Tx,1)==1));
        Ratio=SubjectReference./TemplateReference;
        cost(index) = sum(abs((mean(corrmyelin./Ratio, 2) - Template)./Template));

        disp(['T: smooth ' num2str(smooth) ' ratio ' num2str(Ratio) ' slope ' num2str(slope(index)) ' inter ' num2str(intercept) ' value ' num2str(cost(index))]);
        
        end
        
        %[slope(index) intercept] = findAFIRatioLR(leftdata(bothroi), rightdata(bothroi), leftSB1Tx(bothroi), rightSB1Tx(bothroi));
        
        %disp(['smooth ' num2str(smooth) ' value: ' num2str(1-cost(index))]);
    end
end


