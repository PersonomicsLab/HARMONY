function [ output_args ] = TFMregression(tICAtcs,dtseries,voldtseries,BC,BCvol,out,outvol,wbcommand)
tICAtcs=normalise(load(tICAtcs));
dtseries=ciftiopen(dtseries,wbcommand);
if ~strcmp(voldtseries,'NONE')
    voldtseries=ciftiopen(voldtseries,wbcommand);
end
if ~strcmp(BC,'NONE')
    BC=ciftiopen(BC,wbcommand);
end
if ~strcmp(BCvol,'NONE')
    BCvol=ciftiopen(BCvol,wbcommand);
end

betatICA=dtseries;
betatICA.cdata=(pinv(tICAtcs)*dtseries.cdata')';
if ~strcmp(voldtseries,'NONE')
    volbetatICA=voldtseries;
    volbetatICA.cdata=(pinv(tICAtcs)*voldtseries.cdata')';
end
if ~strcmp(BC,'NONE')
    betatICA.cdata=(betatICA.cdata./repmat(BC.cdata,1,size(betatICA.cdata,2)))*100;
end
if ~strcmp(BCvol,'NONE')
    volbetatICA.cdata=(volbetatICA.cdata./repmat(BCvol.cdata,1,size(volbetatICA.cdata,2)))*100;
end

ciftisavereset(betatICA,out,wbcommand);
ciftisavereset(volbetatICA,outvol,wbcommand);

end

