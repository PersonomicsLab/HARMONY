function [ output_args ] = ICADualRegression(txtfile,wbcommand,ICATemplate,outputptseries,outputdconn,ICAdLabel,ext,outputspatialmaps,TR,NumRuns,rundualregression)
%Perform Dual Regression
switch rundualregression
    case 'true'
        fid = fopen(txtfile);
        txtfileArray = textscan(fid,'%s');

        txtfileArray = txtfileArray{1,1};

        ICATemplate = ciftiopen(ICATemplate,wbcommand);

        spatialmaps = normalise(ICATemplate.cdata,1);

        PINV = pinv(spatialmaps);

        for i=1:length(txtfileArray)
            dtseriesName = txtfileArray{i,1}
            dtseries = ciftiopen([dtseriesName '.d' ext],wbcommand);

            runbetatcs = PINV * demean(dtseries.cdata);

            if i == 1
                betatcs = demean(runbetatcs,2);
                tcs = demean(dtseries.cdata,2); 
            elseif i > 1
                betatcs = [betatcs demean(runbetatcs,2)];
                tcs = [tcs demean(dtseries.cdata,2)]; 
            end    

        end

        dlmwrite(txtfile,betatcs','delimiter','\t','precision','%10.8f');
    case 'false'
        betatcs = load(txtfile)';
end
        
if ~strcmp(ICAdLabel,'NONE')
    cii = ciftiopen([outputptseries '.p' ext],wbcommand); 
    ciilabel = ciftiopen(ICAdLabel,wbcommand); 
    cii.cdata = betatcs(unique(ciilabel.cdata),:);
    ciftisave(cii,[outputptseries '.p' ext],wbcommand);
    
    if strcmp(ext,'tseries.nii')
        MGT = mean(cii.cdata,1)';
        betaMGT = pinv(MGT) * cii.cdata';
        cii.cdata = cii.cdata - (MGT * betaMGT)';
        ciftisave(cii,[outputptseries '_mgtr.p' ext],wbcommand);
    end
    
    if ~strcmp(outputdconn,'NONE')
        mkdir(outputptseries);
        dlmwrite([outputptseries '/File.txt'],betatcs','delimiter','\t','precision','%10.8f');

        %Prepare TCS
        ts=nets_load(outputptseries,TR,0);
        %NumRuns=length(txtfileArray);
        ts.Nsubjects=ts.Nsubjects*NumRuns;
        ts.NtimepointsPerSubject=ts.NtimepointsPerSubject/NumRuns;
        
        cii = ciftiopen([outputdconn '.pconn.nii'],wbcommand); 
        
        %Calculate Full Correlation Netmats
        netmat2=nets_r2z(ts, nets_makemats(ts,'corr') );
        [Znet2,Tnet2]=nets_consistency(netmat2,0,1);       
        cii.cdata = Znet2;
        ciftisave(cii,[outputdconn '.pconn.nii'],wbcommand);
        
        %Calculate MGTR Correlation Netmats
        netmat2=nets_r2z(ts, nets_makemats(ts,'rcorr') );
        [Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        cii.cdata = Znet2;
        ciftisave(cii,[outputdconn '_mgtr.pconn.nii'],wbcommand);

        %Calculate Partial Correlation Netmats
        %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'icov') );
        netmat2=nets_r2z_icov(ts, nets_makemats(ts,'ridgep',1) ); %Partial-correlation netmats with Tikhonov regularisation
        [Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        cii.cdata = Znet2;
        ciftisave(cii,[outputdconn '_partial.pconn.nii'],wbcommand);
                
        rmdir(outputptseries,'s');
    end
end

if strcmp(rundualregression,'true') && ~strcmp(outputspatialmaps,'NONE')

    out = ICATemplate;

    betatcs = normalise(betatcs,2);
    %betaICA = (pinv(betatcs)' * tcs')';
    betaICA = tcs * pinv(betatcs')';
    out.cdata = betaICA;
    ciftisave(out,outputspatialmaps,wbcommand); 
end

end
