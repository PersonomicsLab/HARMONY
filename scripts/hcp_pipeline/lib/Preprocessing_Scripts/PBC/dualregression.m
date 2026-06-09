function [ output_args ] = dualregression(inputspatialmaps,inputdtseries,outputspatialmaps,wbcommand)
%Perform Dual Regression

inputdtseries = ciftiopen(inputdtseries,wbcommand);

%tcs = demean(inputdtseries.cdata);

tcs = normalise(inputdtseries.cdata);

%tcs = inputdtseries.cdata;

inputspatialmaps = ciftiopen(inputspatialmaps,wbcommand);

spatialmaps = normalise(inputspatialmaps.cdata,1);

%Original Data Case
betatcs = pinv(spatialmaps) * tcs;
betatcs = normalise(betatcs,2);
betaICA = (pinv(betatcs)' * tcs')';                                   
out = inputspatialmaps;
out.cdata = betaICA;
ciftisave(out,outputspatialmaps,wbcommand); 

end
