function [ pconnout ] = MakeParcellatedConnectomes(pconnbasename,wbcommand)

    ptseries = ciftiopen([pconnbasename '.ptseries.nii'],wbcommand);
    ptseries.cdata = demean(ptseries.cdata,2); %I think this is the same as nets_load with the demean along dimension 1 of a transposed matrix
    cii = ciftiopen([pconnbasename '.pconn.nii'],wbcommand); 
   
    for z=[0 1]
        if z==0
            zstr='';
        elseif z==1
            zstr='_z';
        end    

        ts.ts = ptseries.cdata';
        ts.Nsubjects=1;
        ts.NtimepointsPerSubject=size(ts.ts,1);
        ts.Nnodes=size(ts.ts,2);

        %Calculate Full Correlation Netmats
        %netmat2=nets_r2z(ts, nets_makemats(ts,'corr') );
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);     
        netmats = nets_netmats(ts,z,'corr');
        tstr= '';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{1,1} = cii;
        pconnout{1,2} = tstr; 

        %Calculate MGTR Correlation Netmats
        %netmat2=nets_r2z(ts, nets_makemats(ts,'rcorr') );
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        netmats = nets_netmats(ts,z,'rcorr');
        tstr= '_mgtr';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{2,1} = cii;
        pconnout{2,2} = tstr; 

        %Calculate Partial Correlation Netmats
        %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'pcorr') );
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        netmats = nets_netmats(ts,z,'partial');
        tstr = '_partial';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        %cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{3,1} = cii;
        pconnout{3,2} = tstr; 

        %Calculate Partial Correlation Netmats
        %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'ridgep',1) ); %Partial-correlation netmats with Tikhonov regularisation
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        netmats = nets_netmats(ts,z,'ridgep',1);
        tstr = '_partial_ridgep1';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        %cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{4,1} = cii;
        pconnout{4,2} = tstr; 

        %Calculate Partial Correlation Netmats
        %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'ridgep',1) ); %Partial-correlation netmats with Tikhonov regularisation
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        netmats = nets_netmats(ts,z,'ridgep',0.01);
        tstr = '_partial_ridgep001';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        %cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{5,1} = cii;
        pconnout{5,2} = tstr; 

        %Calculate Partial Correlation Netmats
        %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'ridgep',1) ); %Partial-correlation netmats with Tikhonov regularisation
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        netmats = nets_netmats(ts,z,'ridgep',0.5);
        tstr = '_partial_ridgep05';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        %cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{5,1} = cii;
        pconnout{5,2} = tstr; 
        
        %Calculate Partial Correlation Netmats
        %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'ridgep',1) ); %Partial-correlation netmats with Tikhonov regularisation
        %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
        netmats = nets_netmats(ts,z,'ridgep',0.23);
        tstr = '_partial_ridgep023';
        cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
            factor=1;
        elseif z==1
            factor=max(max(cii.cdata));
        end
        %cii.cdata(eye(ts.Nnodes)>0)=factor;
        ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
        pconnout{5,1} = cii;
        pconnout{5,2} = tstr; 

    end

    z=0;
    zstr='';
    
    %Calculate Full Correlation Netmats
    %netmat2=nets_r2z(ts, nets_makemats(ts,'cov') );
    %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);     
    netmats = nets_netmats(ts,z,'cov');
    tstr= '_cov';
    cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
    if z==0
        factor=1;
    elseif z==1
        factor=max(max(cii.cdata));
    end
    %cii.cdata(eye(ts.Nnodes)>0)=factor;
    ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
    pconnout{1,1} = cii;
    pconnout{1,2} = tstr; 

    %Calculate MGTR Correlation Netmats
    %netmat2=nets_r2z(ts, nets_makemats(ts,'rcov') );
    %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
    netmats = nets_netmats(ts,z,'rcov');
    tstr= '_cov_mgtr';
    cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
    if z==0
        factor=1;
    elseif z==1
        factor=max(max(cii.cdata));
    end
    %cii.cdata(eye(ts.Nnodes)>0)=factor;
    ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
    pconnout{2,1} = cii;
    pconnout{2,2} = tstr; 

    %Calculate Partial Correlation Netmats
    %netmat2=nets_r2z_icov(ts, nets_makemats(ts,'icov') );
    %[Znet2,Tnet2]=nets_consistency(netmat2,0,1);
    netmats = nets_netmats(ts,z,'icov');
    tstr = '_cov_partial';
    cii.cdata = reshape(netmats,ts.Nnodes,ts.Nnodes);
        if z==0
        factor=1;
    elseif z==1
        factor=max(max(cii.cdata));
    end
    %cii.cdata(eye(ts.Nnodes)>0)=factor;
    ciftisave(cii,[pconnbasename zstr tstr '.pconn.nii'],wbcommand);
    pconnout{3,1} = cii;
    pconnout{3,2} = tstr; 

end
