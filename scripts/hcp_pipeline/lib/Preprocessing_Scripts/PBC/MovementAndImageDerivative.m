function [ dMotion dIntensityOrig dIntensityNew ciftiinputOrig ciftiinputNew Nuisance ] = MovementAndImageDerivative(subject,motionparameters,ICAs,iICAs,ciftiinputOrig,ciftiinputNew,output,wbcommand,criterion)
%function [ dMotion dIntensityOrig dIntensityNew dIntensityFinal ciftiinputOrig ciftiinputNew ICAregScrubdtseries nuisance ] = MovementAndImageDerivative(subject,motionparameters,ICAs,iICAs,ciftiinputOrig,ciftiinputNew,ciftioutput,output,wbcommand,criterion)

%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
radius=50; %mm
skipframes=0;
motionparameters = load(motionparameters);
datfile = motionparameters;
d=size(datfile);

% convert the rotational mvmt to mm movement 
%mcflirt_acc does not output columns in the same order as rdat, also angles
%are stored in radians not degrees
mvm=zeros(d(1),6);
mvm(:,1)=datfile(:,4);
mvm(:,2)=datfile(:,5);
mvm(:,3)=datfile(:,6);
mvm(:,4)=convert_deg_to_mm((datfile(:,1)*(180/pi())),radius);
mvm(:,5)=convert_deg_to_mm((datfile(:,2)*(180/pi())),radius);
mvm(:,6)=convert_deg_to_mm((datfile(:,3)*(180/pi())),radius);

%dmvm = [mvm(2,:)-mvm(1,:);(mvm(1:end-2,:)-mvm(3:end,:))/2;mvm(end,:)-mvm(end-1,:)];

dmvm = [mvm(2:end,:)-mvm(1:end-1,:);mvm(end,:)-mvm(end-1,:)];

dMotion = sum(abs(dmvm),2);
%startframe=skipframes+1;
%meancol=mean(mvm(startframe:end,:),1);
%stdcol=std(mvm(startframe:end,:),1);
%[rmstotal rmscol]=calc_rms(mvm(startframe:end,1),mvm(startframe:end,2),mvm(startframe:end,3),mvm(startframe:end,4),mvm(startframe:end,5),mvm(startframe:end,6));
%rmstrans=sqrt(sum(rmscol(1,1:3).^2));
%rmsrot=sqrt(sum(rmscol(1,4:6).^2));
%motion = rmstotal;

cifti = ciftiopen(ciftiinputOrig,wbcommand);
%a = (cifti.cdata - mean(mean(cifti.cdata)));
dtseries = cifti;
ciftiinputOrig = cifti;
ciftiinputOrig.cdata = detrend(dtseries.cdata')' - (detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata))) * (pinv(detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata))))*detrend(dtseries.cdata')))';
a = cifti.cdata';
datamean=mean(mean(a));

%dIntensity=(sqrt(mean(([a(2,:)-a(1,:);(a(1:end-2,:)-a(3:end,:))/2;a(end,:)-a(end-1,:)]).^2,2))/mean(mean(a)))*10;
dIntensityOrig = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*100;
%dIntensity=sum(abs([a(2,:)-a(1,:);(a(1:end-2,:)-a(3:end,:))/2;a(end,:)-a(end-1,:)]),2);

cifti = ciftiopen(ciftiinputNew,wbcommand);
ciftiinputNew = cifti;
a = cifti.cdata';
dIntensityNew = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*100;

%[n xout] = hist(dIntensityNew,10);
%m = mean(dIntensityNew)+(std(dIntensityNew)*0.5);
%m=xout(1)+criterion;

[n xoutII] = hist(dIntensityOrig,10);
mII=xoutII(1)+criterion;

%scrubind = find(dIntensityNew >= m);

%if ~isempty(scrubind) 

%    scrubEVs = zeros(length(dIntensityNew),length(scrubind));

%    for i=1:length(scrubind)
%        scrubEVs(scrubind(i),i) = 1;
%    end
%    scrubEVs = [ones(length(dIntensityNew),1) scrubEVs];
    %scrubEVs = ones(length(dIntensityNew),1);
    ICAs = load(ICAs);
    iICAs = load(iICAs);
    Nuisance = [ones(size(dtseries.cdata,2),1) ICAs(:,iICAs) detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))];
    a = Nuisance;
    scalemean = mean(dMotion);
    dNuisance = sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2));
    dNuisance = (dNuisance ./ mean(dNuisance)) .* scalemean; 
    %ICAregScrubdtseries = dtseries;
    %ICAregScrubdtseries.cdata = detrend((dtseries.cdata - ([ICAs(:,iICAs) (mean(dtseries.cdata)'-mean(mean(dtseries.cdata))) scrubEVs] * (pinv([ICAs(:,iICAs) (mean(dtseries.cdata)'-mean(mean(dtseries.cdata))) scrubEVs])*dtseries.cdata'))')')';
    %ICAregScrubdtseries.cdata = detrend(((dtseries.cdata-mean(mean(dtseries.cdata))) - ([ICAs(:,iICAs) (mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))] * (pinv([ICAs(:,iICAs) (mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))])*(dtseries.cdata-mean(mean(dtseries.cdata)))'))')')';
    %ICAregScrubdtseries.cdata = detrend(dtseries.cdata')' - ([ones(size(dtseries.cdata,2),1) ICAs(:,iICAs) detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))] * (pinv([ones(size(dtseries.cdata,2),1) ICAs(:,iICAs) detrend(mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))])*detrend(dtseries.cdata')))';

    %ICAregScrubdtseries.cdata = dtseries.cdata - ([ICAs(:,iICAs) mean(dtseries.cdata)' scrubEVs] * (pinv([ICAs(:,iICAs) mean(dtseries.cdata)' scrubEVs])*dtseries.cdata'))';
    %nuisance = [ICAs(:,iICAs) (mean(dtseries.cdata)'-mean(mean(dtseries.cdata)))];
    %nuisance = scrubEVs;
    %ICAregScrubdtseries.cdata = ciftiinputNew.cdata - (scrubEVs * (pinv(scrubEVs)*ciftiinputNew.cdata'))';
    %ciftisave(ICAregScrubdtseries,ciftioutput,wbcommand);
    %a = ICAregScrubdtseries.cdata';
    %dIntensityFinal = (sqrt(mean(([a(2:end,:)-a(1:end-1,:);a(end,:)-a(end-1,:)]).^2,2))/datamean)*100;
%else
    %nuisance = ones(length(dIntensityNew),1);
    %ICAregScrubdtseries = cifti;
    %dIntensityFinal = dIntensityNew;
    %ciftisave(ICAregScrubdtseries,ciftioutput,wbcommand);
%end

%correlation = corrcoef([dMotion dIntensityOrig dIntensityNew dIntensityFinal]);
correlation = corrcoef([dMotion dIntensityOrig dIntensityNew dNuisance]);

%h = figure; subplot(2,1,1); plot(dMotion); axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); title(['Subject: ' subject '. Grey Matter Data Mean: ' num2str(round(datamean)) '. Frame Exclusion Criterion: Baseline DVARS + ' num2str(criterion) '.']);
%subplot(2,1,2); plot(dIntensityOrig, 'r'); hold on; plot(dIntensityNew, 'Color', [0 .75 0]); hold on; hold on; plot(dIntensityFinal, 'b'); plot(m(:,ones(1,length(dIntensityNew))), 'k'); legend({['PreICA: r=' num2str(correlation(1,2))];['PostICA: r=' num2str(correlation(1,3))];['PostBugfix: r=' num2str(correlation(1,4))]},'Location','Best'); axis([0 length(dMotion) 0 8]); xlabel('TR'); ylabel('DVARS(\Delta%BOLDx100)'); title(['Threshold DVARS: ' num2str(m) ' (' num2str(mII) '). Number of Frames Excluded: ' num2str(length(find(dIntensityNew >= m))) ' (' num2str(length(find(dIntensityOrig >= mII))) '). Percent: ' num2str((length(find(dIntensityNew >= m))./length(dIntensityNew))*100) ' (' num2str((length(find(dIntensityOrig >= mII))./length(dIntensityOrig))*100) ').']);

h = figure; subplot(2,1,1); plot(dMotion); hold on; plot(dNuisance, 'r'); axis([0 length(dMotion) 0 3]); xlabel('TR'); ylabel('FD(mm)'); legend({'FD';['Nuisance: r=' num2str(correlation(1,4))]},'Location','Best'); title(['Subject: ' subject '. Grey Matter Data Mean: ' num2str(round(datamean)) '. Frame Exclusion Criterion: Baseline DVARS + ' num2str(criterion) '.']);
subplot(2,1,2); plot(dIntensityOrig, 'r'); hold on; plot(dIntensityNew, 'Color', [0 .75 0]); hold on; plot(mII(:,ones(1,length(dIntensityNew))), 'k'); legend({['PreICA: r=' num2str(correlation(1,2))];['PostICA: r=' num2str(correlation(1,3))]},'Location','Best'); axis([0 length(dMotion) 0 8]); xlabel('TR'); ylabel('DVARS(\Delta%BOLDx100)'); title(['Threshold DVARS: ' num2str(mII) '. Number of Frames Excluded: ' num2str(length(find(dIntensityOrig >= mII))) ' . Percent: ' num2str((length(find(dIntensityOrig >= mII))./length(dIntensityOrig))*100) '.']);


print(h,'-dpng',[output '.png']);

%dlmwrite([output '.txt'],[dMotion dIntensityOrig dIntensityNew dIntensityFinal], 'delimiter', '\t'); 
%dlmwrite([output '.csv'],[correlation(1,3) - correlation(1,2) correlation(1,4) - correlation(1,2) (length(find(dIntensityNew >= m)) - length(find(dIntensityOrig >= mII)))]);

dlmwrite([output '.txt'],[dMotion dIntensityOrig dIntensityNew ], 'delimiter', '\t'); 
dlmwrite([output '.csv'],[correlation(1,3) - correlation(1,2) length(find(dIntensityNew >= mII))]);

end

function [deg] = convert_deg_to_mm(deg,radius)

deg=deg*(2*radius*pi/360);

end

function [totrms rms] = calc_rms(varargin)

% feed in arbitrary number of columns

d=size(varargin);
for i=1:d(2)
    vals(:,i)=varargin{1,i};
    rms(1,i)=sqrt(mean(vals(:,i).^2));
end

totrms=sqrt(sum(rms.^2));

end