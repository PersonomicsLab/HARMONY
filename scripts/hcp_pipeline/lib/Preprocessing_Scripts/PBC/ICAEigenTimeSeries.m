function [ output_args ] = ICAEigenTimeSeries(txtfile,wbcommand,ICATemplate,outputptseries,outputdconn,ICAdLabel,ext,outputspatialmaps,TR,NumRuns,rundualregression)
%Perform Dual Regression
switch rundualregression
    case 'true'

        fid = fopen(txtfile);
        txtfileArray = textscan(fid,'%s');

        txtfileArray = txtfileArray{1,1};

        ICATemplate=ciftiopen(ICATemplate,wbcommand); GM=ICATemplate.cdata;
        GM=GM.*repmat(sign(mean(GM)),size(GM,1),1)./repmat(max(abs(GM)),size(GM,1),1);

        for i=1:length(txtfileArray)
            dtseriesName = txtfileArray{i,1}
            dtseries = ciftiopen([dtseriesName '.d' ext],wbcommand);

            grot=demean(dtseries.cdata); 
            NODEts=zeros(size(grot,2),size(GM,2));
            for jj=1:size(GM,2)
                GMi=demean(GM(:,setdiff(1:size(GM,2),jj)));     % extract all the group spatial maps except the one in question
                pGMi=pinv(GMi);
                GMj=GM(:,jj)-GMi*(pGMi*demean(GM(:,jj)));       % regress all N-1 maps out of the 1 map
                grotd=demean(grot-GMi*(pGMi*grot),2);           % regress all N-1 maps out of the timeseries data
                grotdSTD=max(std(grotd,[],2),eps);              % estimate temporal-STD for normalisation
                [uu,ss,vv]=ss_svds( double(repmat(GMj./grotdSTD,1,size(grotd,2)) .* grotd) ,1);
                vv= sign(mean(uu(GMj>.5))) * prctile( abs(uu(GMj>.5)).*grotdSTD(GMj>.5) , 50) * ss * vv;
                NODEts(:,jj)=vv;
            end

            if i == 1
                betatcs = NODEts';
                tcs = demean(dtseries.cdata,2); 

            elseif i > 1
                betatcs = [betatcs NODEts'];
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

%%%%Eigts3

% read group-ICA spatial maps
% BO=ciftiopen(sprintf('%s/MIGP+ICA/rfMRI_REST.ica_d%d_MSMAllDeDriftFinal_d26/melodic_IC.dscalar.nii',GO,d),WBC); GM=BO.cdata; clear BO;
% GM=GM.*repmat(sign(mean(GM)),size(GM,1),1)./repmat(max(abs(GM)),size(GM,1),1);  % make all individual group maps have a positive peak, and of peak height=1
% 
% for i=(subjectID-1)*4+1:subjectID*4
%   BO=ciftiopen(ff{i},WBC);  grot=demean(BO.cdata);  % demean vertically (each spatial map) because we're about to do spatial regression
%   NODEts=zeros(size(grot,2),size(GM,2));
%   for jj=1:size(GM,2)
%     GMi=demean(GM(:,setdiff(1:size(GM,2),jj)));     % extract all the group spatial maps except the one in question
%     pGMi=pinv(GMi);
%     GMj=GM(:,jj)-GMi*(pGMi*demean(GM(:,jj)));       % regress all N-1 maps out of the 1 map
%     grotd=demean(grot-GMi*(pGMi*grot),2);           % regress all N-1 maps out of the timeseries data
%     grotdSTD=max(std(grotd,[],2),eps);              % estimate temporal-STD for normalisation
%     [uu,ss,vv]=ss_svds( double(repmat(GMj./grotdSTD,1,size(grotd,2)) .* grotd) ,1);
%     vv= sign(mean(uu(GMj>.5))) * prctile( abs(uu(GMj>.5)).*grotdSTD(GMj>.5) , 50) * ss * vv;
%     NODEts(:,jj)=vv;
%   end
%   t=sprintf('%s/dr_stage1_subject%.5d.txt',DRout,i-1); 
%   dlmwrite(t,NODEts,'delimiter',' ');
% end


%%%%Eigts2

%BO=ciftiopen(sprintf('%s/groupPCA_d%d_d%d.ica/melodic_IC.dtseries.nii',GO,dPCA,d),WBC); GM=BO.cdata; clear BO;
%GM=GM.*repmat(sign(mean(GM)),size(GM,1),1)./repmat(max(abs(GM)),size(GM,1),1);  % make all individual group maps have a positive peak, and of peak height=1
%matlabpool(12);
%parfor i=1:Nsub
%  i
%  BO=ciftiopen(ff{i},WBC);  grot=demean(BO.cdata);  % demean vertically (each spatial map) because we're about to do spatial regression
%  NODEts=zeros(size(grot,2),size(GM,2));
%  for jj=1:size(GM,2)
%    GMi=demean(GM(:,setdiff(1:size(GM,2),jj)));    % all the group spatial maps except the one in question
%    pGMi=pinv(GMi);
%    grot2=demean(grot-GMi*(pGMi*grot),2);  % demean horizontally because we're about to estimate the first temporal eigenvector
%    GMj=GM(:,jj)-GMi*(pGMi*demean(GM(:,jj)));
%    [uu,ss,vv]=ss_svds( double(repmat(GMj,1,size(grot2,2)).*grot2) ,1);
%    NODEts(:,jj)=sign(mean(uu))*ss*max(abs(uu))*vv;
%  end
%  t=sprintf('%s/dr_stage1_subject%.5d.txt',DRout,i-1); 
%  dlmwrite(t,NODEts,'delimiter',' ');
%end


%%%%Eigts1

% read group-ICA spatial maps
%BO=ciftiopen('a3_group_melodic_IC',WBC); GM=BO.cdata; clear BO;
%GM=GM.*repmat(sign(mean(GM)),size(GM,1),1)./repmat(max(abs(GM)),size(GM,1),1);
%matlabpool(12);
%parfor i=1:Nsub    % either 1:120 or 1:480  (etc)
%  i
%  BO=ciftiopen(subjectORrunFIXCLEANDTSERIES{i},WBC);  grot=demean(BO.cdata,2);
%  NODEts=zeros(size(grot,2),size(GM,2));
%  for jj=1:size(GM,2)
%    jj
%    [uu,ss,vv]=ss_svds( double(repmat(GM(:,jj),1,size(grot,2)).*grot) ,1);
%    NODEts(:,jj)=sign(mean(uu))*ss*max(abs(uu))*vv;
%  end
%  t=sprintf('OUTPUTDIR/dr_stage1_subject%.5d.txt',i-1);
%  dlmwrite(t,NODEts,'delimiter',' ');
%end


%%%%



end
