function [ output_args ] = fcMRINuisence(TCS,Regressors,Resid,low,hi,TR,type)
%Nuisence Regression and Temporal Filtering

TCS = gifti(TCS);
TCS = TCS.cdata;
OrigRegressors = load(Regressors);

TCSmean = mean(TCS)';

Regressors = OrigRegressors - TCSmean * (pinv(TCSmean) * OrigRegressors);

Regressors = [Regressors TCSmean];

ResidTCS = (TCS' - Regressors * (pinv(Regressors) * TCS'))';

ResidTCS = detrend(ResidTCS')';

ResidTCS = single(filtfiltwrapper(ResidTCS',low,hi,TR,type))';

meanIMG = mean(TCS,2);

stdev = std(TCS,[],2);

cov = abs(meanIMG) ./ stdev;

meanIMGresid = mean(ResidTCS,2);

stdevresid = std(ResidTCS,[],2);

covresid = abs(meanIMGresid) ./ stdevresid;

stats = [meanIMG stdev cov meanIMGresid stdevresid covresid];

save(gifti(ResidTCS),[Resid '.gii'],'ExternalFileBinary');

save(gifti(stats),[Resid '_stats.gii'],'ExternalFileBinary');

end

function  [filtered_signal] = filtfiltwrapper(data, loPassfreq, hiPassfreq, sampleFreq, type)
if nargin == 5
    [b, a]=butter(3, [(loPassfreq/sampleFreq)*2 (hiPassfreq/sampleFreq)*2]);
    filtered_signal = filtfilt(b, a, double(data));
elseif nargin == 4
    if strcmp(type,'low')
        [b, a]=butter(3, [(loPassfreq/sampleFreq)*2],type);
        filtered_signal = filtfilt(b, a, double(data));
    elseif strcmp(type,'high')
        [b, a]=butter(3, [(hiPassfreq/sampleFreq)*2],type);
        filtered_signal = filtfilt(b, a, double(data));
    end
end
end
