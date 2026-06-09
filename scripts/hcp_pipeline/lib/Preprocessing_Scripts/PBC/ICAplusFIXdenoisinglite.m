function ICAplusFIXdenoisinglite(motionparameters,ICAs,noiselist,wbcommand,inputdtseries)
WBC=wbcommand;

DDremove=load(noiselist);

BO=ciftiopen([inputdtseries '.dtseries.nii'],WBC);

confounds=load([motionparameters '.txt']);

BO.cdata = BO.cdata - (confounds * (pinv(confounds) * BO.cdata'))';

ICA=load(sprintf(ICAs));

betaICA = pinv(ICA) * BO.cdata';                                   % beta for ICA (good *and* bad)
BO.cdata = BO.cdata - (ICA(:,DDremove) * betaICA(DDremove,:))';    % cleanup
ciftisave(BO,[inputdtseries '_mr_clean.dtseries.nii'],WBC);

end