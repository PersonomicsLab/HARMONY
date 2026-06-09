function SmoothAFI(SmoothedMyelin,ReceiveCorrection,AFIVolume,LeftSurface,RightSurface,SmoothLower,SmoothUpper,L_ROI,R_ROI,Output,wbcommand)


    TRone='20';
    TRtwo='120';
        
    tmpname = tempname;
    
    SMyelinMaps=ciftiopen(SmoothedMyelin,wbcommand); %Load Smoothed Myelin
    [leftdata leftroi] = cifti_struct_dense_extract_surface_data(SMyelinMaps, 'CORTEX_LEFT');
    [rightdata rightroi] = cifti_struct_dense_extract_surface_data(SMyelinMaps, 'CORTEX_RIGHT');
    ReceiveCorrection=ciftiopen(ReceiveCorrection,wbcommand); 
    SMyelinMaps=SMyelinMaps.cdata./ReceiveCorrection.cdata;
    bothroi = leftroi & rightroi;
    Template=ciftiopen('/media/myelin/brainmappers/Connectome_Project/YA_HCP_Final/S1200_MSMAll3T1071/MNINonLinear/fsaverage_LR32k/Partial.MyelinMap_GroupCorr_MSMAll.32k_fs_LR.dscalar.nii',wbcommand);
    Template=Template.cdata;

    unix([wbcommand ' -volume-to-surface-mapping ' AFIVolume ' ' strrep(LeftSurface,'SURFACE','midthickness') ' ' tmpname 'L.func.gii -ribbon-constrained ' strrep(LeftSurface,'SURFACE','white') ' ' strrep(LeftSurface,'SURFACE','pial') ' -volume-roi ' L_ROI]);
    unix([wbcommand ' -volume-to-surface-mapping ' AFIVolume ' ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname 'R.func.gii -ribbon-constrained ' strrep(RightSurface,'SURFACE','white') ' ' strrep(RightSurface,'SURFACE','pial') ' -volume-roi ' R_ROI]);
    unix([wbcommand ' -cifti-create-dense-from-template ' SmoothedMyelin ' ' tmpname '.dscalar.nii -metric CORTEX_LEFT ' tmpname 'L.func.gii -metric CORTEX_RIGHT ' tmpname 'R.func.gii']);
    unix([wbcommand ' -cifti-dilate ' tmpname '.dscalar.nii COLUMN 5 5 ' tmpname '.dscalar.nii -nearest -left-surface ' strrep(LeftSurface,'SURFACE','midthickness') ' -right-surface ' strrep(RightSurface,'SURFACE','midthickness')]);
    unix([wbcommand ' -cifti-math "180 / PI * acos((' TRtwo ' / ' TRone ' * frametwo / frameone - 1) / (' TRtwo ' / ' TRone ' - frametwo / frameone))" ' tmpname '.dscalar.nii -fixnan 0 -var frameone ' tmpname '.dscalar.nii -select 1 1 -var frametwo ' tmpname '.dscalar.nii -select 1 2']);

    AFI=ciftiopen([tmpname '.dscalar.nii'],wbcommand); %AFI without smoothing
    AFI.cdata=AFI.cdata/50;
    fracOver = sum(AFI.cdata(:) > 1) / prod(size(AFI.cdata)); %store how many are beyond the ideal threshold
    AFIMEAN=mean(AFI.cdata);
    unix(['rm ' tmpname 'L.func.gii ' tmpname 'R.func.gii ' tmpname '.dscalar.nii']);

    [smooth correctionfac slope val] = Optimize(SmoothLower, SmoothUpper, SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, 'T');
    Flag=1;
    
%    if smooth>(SmoothUpper-0.1) || smooth<(SmoothLower+0.1)
%        [smooth correctionfac slope val] = Optimize(SmoothLower, SmoothUpper, SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, 'LR');        
%        Flag=2;
%    end
    
    dlmwrite(Output,[smooth correctionfac slope val Flag],',');
end

function [smooth correctionfac slope val] = Optimize(SmoothLower, SmoothUpper, SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, type) 

    lowguess = SmoothLower;
    highguess = SmoothUpper;
    searchratio = 1 - 2 / (sqrt(5) + 1); % 1 - inverse of golden ratio
    currange = highguess - lowguess;
    points = [lowguess, lowguess + searchratio * currange, highguess - searchratio * currange, highguess];
    [vals correctionfac slope] = mycost(points, SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, type); %more arguments go here
    precision = 0.01; 
    while points(4) - points(1) > precision
        %disp(points);
        if vals(2) < vals(3)
            points(3:4) = points(2:3); vals(3:4) = vals(2:3);
            currange = points(4) - points(1);
            points(2) = points(1) + searchratio * currange;
            [vals(2) correctionfac(2) slope(2)] = mycost(points(2), SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, type); %more arguments go here
        else
            points(1:2) = points(2:3); vals(1:2) = vals(2:3);
            currange = points(4) - points(1);
            points(3) = points(4) - searchratio * currange;
            [vals(3) correctionfac(3) slope(3)] = mycost(points(3), SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, type); %more arguments go here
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

function [cost correctionfac slope] = mycost(points, SmoothedMyelin, AFIVolume, LeftSurface, RightSurface, L_ROI, R_ROI, Template, SMyelinMaps, leftdata, rightdata, bothroi, AFIMEAN, fracOver, wbcommand, type)
    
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
        
        unix([wbcommand ' -volume-smoothing ' AFIVolume ' ' num2str(smooth) ' ' tmpname 'L.nii.gz -fwhm -roi ' L_ROI ' -fix-zeros']); %Smooth data
        unix([wbcommand ' -volume-smoothing ' AFIVolume ' ' num2str(smooth) ' ' tmpname 'R.nii.gz -fwhm -roi ' R_ROI ' -fix-zeros']); %Smooth data
        unix([wbcommand ' -volume-math "LEFT+RIGHT" ' tmpname '.nii.gz -var LEFT ' tmpname 'L.nii.gz -var RIGHT ' tmpname 'R.nii.gz']);
        unix([wbcommand ' -volume-to-surface-mapping ' tmpname '.nii.gz ' strrep(LeftSurface,'SURFACE','midthickness') ' ' tmpname 'L.func.gii -ribbon-constrained ' strrep(LeftSurface,'SURFACE','white') ' ' strrep(LeftSurface,'SURFACE','pial') ' -volume-roi ' L_ROI]);
        unix([wbcommand ' -volume-to-surface-mapping ' tmpname '.nii.gz ' strrep(RightSurface,'SURFACE','midthickness') ' ' tmpname 'R.func.gii -ribbon-constrained ' strrep(RightSurface,'SURFACE','white') ' ' strrep(RightSurface,'SURFACE','pial') ' -volume-roi ' R_ROI]);
        unix([wbcommand ' -cifti-create-dense-from-template ' SmoothedMyelin ' ' tmpname '.dscalar.nii -metric CORTEX_LEFT ' tmpname 'L.func.gii -metric CORTEX_RIGHT ' tmpname 'R.func.gii']);
        unix([wbcommand ' -cifti-dilate ' tmpname '.dscalar.nii COLUMN 5 5 ' tmpname '.dscalar.nii -nearest -left-surface ' strrep(LeftSurface,'SURFACE','midthickness') ' -right-surface ' strrep(RightSurface,'SURFACE','midthickness')]);

        smoothmaps = cifti_read([tmpname '.dscalar.nii']); %load the map values before the AFI calculation overwrites it

        TRone='20';
        TRtwo='120';
        unix([wbcommand ' -cifti-math "180 / PI * acos((' TRtwo ' / ' TRone ' * frametwo / frameone - 1) / (' TRtwo ' / ' TRone ' - frametwo / frameone))" ' tmpname '.dscalar.nii -fixnan 0 -var frameone ' tmpname '.dscalar.nii -select 1 1 -var frametwo ' tmpname '.dscalar.nii -select 1 2']);

        SAFI=ciftiopen([tmpname '.dscalar.nii'],wbcommand);
        SAFI.cdata=SAFI.cdata/50;
        
        %adjustment for smoothing changing the mean AFI - modify the original maps and recompute
        %AFI is a function of the ratio of the two maps, so we can fix it by modifying just the numerator (second map)
        [~, sortperm] = sort(SAFI.cdata, 'descend');
        fixindex = sortperm(round(fracOver * length(SAFI.cdata))); %make this index work out to be "50"
        TRratio = 120 / 20;
        desiredratio = (1 + TRratio * cos(50 * pi / 180)) / (TRratio + cos(50 * pi / 180)); %compute desired ratio for given flip angle and TRs
        desiredsanity = 180 / pi * acos((TRratio * desiredratio - 1) / (TRratio - desiredratio))
        correctionfac(index) = desiredratio / (smoothmaps.cdata(fixindex, 2) ./ (smoothmaps.cdata(fixindex, 1))); %scaling factor (scalar)
        testval = 180 / pi * acos((TRratio * correctionfac(index) .* smoothmaps.cdata(fixindex, 2) / smoothmaps.cdata(fixindex, 1) - 1) / (TRratio - correctionfac(index) .* smoothmaps.cdata(fixindex, 2) / smoothmaps.cdata(fixindex, 1)))
        %fix scaling by modifying the second map, write it back out
        cifti_write_from_template(smoothmaps, [smoothmaps.cdata(:, 1), correctionfac(index) .* smoothmaps.cdata(:, 2)], [tmpname '.dscalar.nii']);
        
        %redo AFI lines
        unix([wbcommand ' -cifti-math "180 / PI * acos((' TRtwo ' / ' TRone ' * frametwo / frameone - 1) / (' TRtwo ' / ' TRone ' - frametwo / frameone))" ' tmpname '.dscalar.nii -fixnan 0 -var frameone ' tmpname '.dscalar.nii -select 1 1 -var frametwo ' tmpname '.dscalar.nii -select 1 2']);
        SAFI=ciftiopen([tmpname '.dscalar.nii'],wbcommand);
        SAFI.cdata=SAFI.cdata/50;
        
        %SAFIMEAN=mean(SAFI.cdata);
        
        %SAFI.cdata=SAFI.cdata./(SAFIMEAN./AFIMEAN);
        unix(['rm ' tmpname '.nii.gz ' tmpname 'L.nii.gz ' tmpname 'R.nii.gz ' tmpname 'L.func.gii ' tmpname 'R.func.gii ' tmpname '.dscalar.nii']);

        leftSAFI = cifti_struct_dense_extract_surface_data(SAFI, 'CORTEX_LEFT');
        rightSAFI = cifti_struct_dense_extract_surface_data(SAFI, 'CORTEX_RIGHT');
        
        switch type
        
        case 'LR'
        

        [slope(index) intercept] = findAFIRatioLR(leftdata(bothroi), rightdata(bothroi), leftSAFI(bothroi), rightSAFI(bothroi));
        corrleftdata = leftdata ./ (leftSAFI * slope(index) + intercept);
        corrrightdata = rightdata ./ (rightSAFI * slope(index) + intercept);
        cost(index) = sum(abs((corrleftdata(bothroi) - corrrightdata(bothroi))./((corrleftdata(bothroi) + corrrightdata(bothroi))/2)));
 

        %Part1=(leftdata(bothroi,1)-rightdata(bothroi,1))./((leftdata(bothroi,1)+rightdata(bothroi,1))/2); Part1(isnan(Part1))=0;
        %Part2=(leftSAFI(bothroi,1)-rightSAFI(bothroi,1))./((leftSAFI(bothroi,1)+rightSAFI(bothroi,1))/2); Part2(isnan(Part2))=0;
        %cost(index)=1-corr(Part1,Part2);
        %cost(index)=1-(eta_calc_pair(Part1,Part2)-0.5)*2;
        %cost(index)=1-(eta_calc_pair(Part1.*weights,Part2.*weights)-0.5)*2;
        
        Ratio=1;

        disp(['LR: smooth ' num2str(smooth) ' ratio ' num2str(Ratio) ' slope ' num2str(slope(index)) ' inter ' num2str(intercept) ' value ' num2str(cost(index))]);
       
        case 'T'

        SAFI=SAFI.cdata;
        
        [slope(index) intercept] = findAFIRatioGroup(SMyelinMaps,SAFI,Template);
        
        corrmyelin = SMyelinMaps ./ (SAFI * slope(index) + intercept);

        TemplateReference=median(Template(round(SAFI,1)==1));
        SubjectReference=median(corrmyelin(round(SAFI,1)==1));
        Ratio=SubjectReference./TemplateReference;
        cost(index) = sum(abs((mean(corrmyelin./Ratio, 2) - Template)./Template));

        disp(['T: smooth ' num2str(smooth) ' ratio ' num2str(Ratio) ' slope ' num2str(slope(index)) ' inter ' num2str(intercept) ' value ' num2str(cost(index))]);
        
        end
        
        %[slope(index) intercept] = findAFIRatioLR(leftdata(bothroi), rightdata(bothroi), leftSAFI(bothroi), rightSAFI(bothroi));
        
        %disp(['smooth ' num2str(smooth) ' value: ' num2str(1-cost(index))]);
    end
end


