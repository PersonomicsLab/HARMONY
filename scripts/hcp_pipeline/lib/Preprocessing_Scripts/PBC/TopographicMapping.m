function [ output_args ] = TopographicMapping(inputdtseries,inputarea,inputaxisone,inputaxistwo,outputaxisonecorrName,outputaxistwocorrName,outputaxisonecovName,outputaxistwocovName,wbcommand,regression,outputdconncorrName,outputrankdconncorrName,outputdconncovName,outputrankdconncovName,ICARegression,ICAComponentList)
%function [ output_args ] = TopographicMapping(inputdtseries,inputarea,inputaxisone,inputaxistwo,outputaxisoneName,outputaxistwoName,outputaxisonexName,outputaxisoneyName,outputaxisonefullName,outputaxistwofullName,outputaxisonexfullName,outputaxisoneyfullName,wbcommand,regression,outputdconnName,outputrankdconnName,varmapName)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
%mode='ALL';
inputdtseries=ciftiopen(inputdtseries,wbcommand);
inputarea=ciftiopen(inputarea,wbcommand);
inputaxisone=ciftiopen(inputaxisone,wbcommand);
inputaxistwo=ciftiopen(inputaxistwo,wbcommand);
outputdconncorr=ciftiopen(outputdconncorrName,wbcommand);
%if ~strcmp(varmapName,'NONE')
%    varmap=ciftiopen(varmapName,wbcommand);
%    varmap.cdata(inputarea.cdata>0)=varmap.cdata(inputarea.cdata>0)/mean(varmap.cdata(inputarea.cdata>0));
%    varmap.cdata(inputarea.cdata==0)=0;
%else
%    varmap.cdata=single(ones(size(inputarea.cdata,1),size(inputarea.cdata,2)));
%    varmap.cdata(inputarea.cdata==0)=0;
%end

outputaxisonecorr=inputaxisone;
outputaxistwocorr=inputaxistwo;
outputaxisonecov=inputaxisone;
outputaxistwocov=inputaxistwo;
%outputaxisonefull=inputaxisone;
%outputaxistwofull=inputaxistwo;
%outputaxisonex=inputaxisone;
%outputaxisoney=inputaxisone;
%outputaxisonexfull=inputaxisone;
%outputaxisoneyfull=inputaxisone;
outputrankdconncorr=outputdconncorr;
outputdconncov=outputdconncorr;
outputrankdconncov=outputdconncorr;

%grot=demean(double(inputdtseries.cdata)'); 
%[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  clear uu ss vv stddevs
%W=[demean(grot)]; clear grot;
%[uu,ss,vv]=svds(W,1000); %clear W uu ss;
%inputdtseries.cdata=vv; %clear vv


if strcmp('NONE',regression)
    inputdtseries.cdata=demean(inputdtseries.cdata')';
elseif strcmp('REGROI',regression)
    inputdtseries.cdata=demean(inputdtseries.cdata')';
    MGT = mean(inputdtseries.cdata(inputarea.cdata>0,:),1)';
    betaMGT = pinv(MGT) * inputdtseries.cdata';
    inputdtseries.cdata = inputdtseries.cdata - (MGT * betaMGT)';
elseif strcmp('REGINVROI',regression)
    inputdtseries.cdata=demean(inputdtseries.cdata')';
    MGT = mean(inputdtseries.cdata(inputarea.cdata==0,:),1)';
    betaMGT = pinv(MGT) * inputdtseries.cdata';
    inputdtseries.cdata = inputdtseries.cdata - (MGT * betaMGT)';
%elseif strcmp('REGINVRSNs',regression)
    %inputdtseries.cdata=demean(inputdtseries.cdata')';
    %betas = pinv(inputdtseries.cdata(inputarea.cdata==1,:)') * inputdtseries.cdata';
    %inputdtseries.cdata = inputdtseries.cdata - (inputdtseries.cdata(inputarea.cdata==1,:)' * betas)'; 
end

if strcmp('NONE',ICARegression)
    inputdtseries.cdata=demean(inputdtseries.cdata')';
else
    %ICAs=normalise(load(ICARegression));
    GM=ciftiopen(ICARegression,wbcommand);
    GM=demean(GM.cdata);
    grot=demean(inputdtseries.cdata);
    ICAs=normalise((pinv(GM)*grot)'); clear GM grot
    if ~strcmp('NONE',ICAComponentList)
        signal=load(ICAComponentList);
        noise=[];
        for i=1:size(ICAs,2)
            if ~ismember(i,signal)
                noise=[noise i];
            end
        end
    else
        noise=ones(size(ICAs,2),1)>0;
    end
    
    betaICA = pinv(ICAs) * inputdtseries.cdata';
    inputdtseries.cdata=inputdtseries.cdata - (ICAs(:,noise) * betaICA(noise,:))';
    %inputdtseries.cdata=(ICAs(:,signal) * betaICA(signal,:))';
end

%if strcmp('ALL',mode)
    ind=find(inputarea.cdata>0);
    %[r p]=paircorr_mod(inputdtseries.cdata',normalise(inputdtseries.cdata(inputarea.cdata>0,:)'));
    [corr p]=paircorr_mod(inputdtseries.cdata',inputdtseries.cdata(inputarea.cdata>0,:)');
    cov = inputdtseries.cdata * inputdtseries.cdata(inputarea.cdata>0,:)';
    %r=r.*repmat(varmap.cdata(varmap.cdata>0)',size(inputarea.cdata,1),1); %Normalize correlations for spatially inhomogeneous unstructured noise variance
    [outmaxr outmaxindcorr]=max(corr,[],2);
    %[outmaxr outmaxindcov]=max(cov,[],2);
    [outmaxr outmaxindcov]=min(corr,[],2);
    %[outmaxp]=min(p,[],2);
    [outjunk sortindcorr]=sort(corr,2,'descend'); 
    %[outjunk sortindcov]=sort(cov,2,'descend'); 
    [outjunk sortindcov]=sort(corr,2); 
    outputaxisonecorr.cdata=inputaxisone.cdata(ind(outmaxindcorr));
    outputaxistwocorr.cdata=inputaxistwo.cdata(ind(outmaxindcorr));
    outputaxisonecov.cdata=inputaxisone.cdata(ind(outmaxindcov));
    outputaxistwocov.cdata=inputaxistwo.cdata(ind(outmaxindcov));
    %outputaxisonefull.cdata=inputaxisone.cdata(ind(sortind));
    %outputaxistwofull.cdata=inputaxistwo.cdata(ind(sortind));
    outputdconncorr.cdata=corr;
    outputdconncov.cdata=cov;
    
    
    out=single(zeros(size(outputdconncorr.cdata,1),size(outputdconncorr.cdata,2)));
    var=size(outputdconncorr.cdata,2);
    for i=1:size(outputdconncorr.cdata,1)
        sortindrow=sortindcorr(i,:);
        outrow=sortindrow;
        outrow(sortindrow)=[var:-1:1];
         out(i,:)=outrow;
    end
    outputrankdconncorr.cdata=out; clear out;
    
    out=single(zeros(size(outputdconncov.cdata,1),size(outputdconncov.cdata,2)));
    var=size(outputdconncov.cdata,2);
    for i=1:size(outputdconncov.cdata,1)
        sortindrow=sortindcov(i,:);
        outrow=sortindrow;
        outrow(sortindrow)=[var:-1:1];
        out(i,:)=outrow;
    end
    outputrankdconncov.cdata=out; clear out;
    
    
% elseif strcmp('BANDS',mode)
%     rangeaxisone=[-180 180];
%     rangeaxistwo=[0 1];
%     subdivs=16;
%     subdivcentersaxisone=[rangeaxisone(1):range(rangeaxisone)/(subdivs-0):rangeaxisone(2)];
%     subdivcentersaxistwo=[rangeaxistwo(1):range(rangeaxistwo)/(subdivs-0):rangeaxistwo(2)];
%     subdivsaxisone=[rangeaxisone(1):range(rangeaxisone)/(subdivs*2):rangeaxisone(2)];
%     subdivsaxistwo=[rangeaxistwo(1):range(rangeaxistwo)/(subdivs*2):rangeaxistwo(2)];
%     for i=1:length(subdivcentersaxisone)-1
%         if i > 1 
%             axisoneverts(i,:)=((inputaxisone.cdata>subdivsaxisone((i-1)*2))&(inputaxisone.cdata<subdivsaxisone((i-1)*2+2)))&(inputarea.cdata>0);
%             axisonetcs(i,:)=mean(inputdtseries.cdata(axisoneverts(i,:)>0,:));
%             axisonecellverts{i}=find(axisoneverts(i,:)>0);
%         elseif i == 1
%             axisoneverts(i,:)=((inputaxisone.cdata<subdivsaxisone(i+1))|(inputaxisone.cdata>subdivsaxisone(end-1)))&(inputarea.cdata>0);
%             axisonetcs(i,:)=mean(inputdtseries.cdata(axisoneverts(i,:)>0,:));
%             axisonecellverts{i}=find(axisoneverts(i,:)>0);
%         end
%     end    
%     for i=1:length(subdivcentersaxistwo)-1
%         axistwoverts(i,:)=((inputaxistwo.cdata>subdivsaxistwo(i*2-1))&(inputaxistwo.cdata<subdivsaxistwo(i*2+1)))&(inputarea.cdata>0);
%         axistwotcs(i,:)=mean(inputdtseries.cdata(axistwoverts(i,:)>0,:));
%         axistwocellverts{i}=find(axisoneverts(i,:)>0);
%     end
%     subdivcentersaxistwo=subdivcentersaxistwo+range(rangeaxistwo)/(subdivs*2);
%     [axisoner axisonep]=paircorr_mod(inputdtseries.cdata',normalise(axisonetcs'));
%     [axistwor axistwop]=paircorr_mod(inputdtseries.cdata',normalise(axistwotcs'));
%     [axisoneoutmaxr axisoneoutmaxind]=max(axisoner,[],2);
%     [axistwooutmaxr axistwooutmaxind]=max(axistwor,[],2);
%     [axisoneoutmaxp]=min(axisonep,[],2);
%     [axistwooutmaxp]=min(axistwop,[],2);
%     [axisoneoutjunk axisonesortind]=sort(axisoner,2,'descend'); 
%     [axistwooutjunk axistwosortind]=sort(axistwor,2,'descend'); 
%     outputaxisonecorr.cdata=subdivcentersaxisone(axisoneoutmaxind)';
%     outputaxistwocorr.cdata=subdivcentersaxistwo(axistwooutmaxind)';
%     outputaxisonefull.cdata=subdivcentersaxisone(axisonesortind)';
%     outputaxistwofull.cdata=subdivcentersaxistwo(axistwosortind)';    
% end

    

%outputaxisonex.cdata=sin(outputaxisonecorr.cdata*pi/180);
%outputaxisoney.cdata=cos(outputaxisonecorr.cdata*pi/180)*-1;
% outputaxisonexfull.cdata=sin(outputaxisonefull.cdata*pi/180);
% outputaxisoneyfull.cdata=cos(outputaxisonefull.cdata*pi/180)*-1;


ciftisave(outputaxisonecorr,outputaxisonecorrName,wbcommand);
ciftisave(outputaxistwocorr,outputaxistwocorrName,wbcommand);
ciftisave(outputaxisonecov,outputaxisonecovName,wbcommand);
ciftisave(outputaxistwocov,outputaxistwocovName,wbcommand);
% ciftisavereset(outputaxisonefull,outputaxisonefullName,wbcommand);
% ciftisavereset(outputaxistwofull,outputaxistwofullName,wbcommand);
% ciftisave(outputaxisonex,outputaxisonexName,wbcommand);
% ciftisave(outputaxisoney,outputaxisoneyName,wbcommand);
% ciftisavereset(outputaxisonexfull,outputaxisonexfullName,wbcommand);
% ciftisavereset(outputaxisoneyfull,outputaxisoneyfullName,wbcommand);
ciftisave(outputdconncorr,outputdconncorrName,wbcommand);
ciftisave(outputrankdconncorr,outputrankdconncorrName,wbcommand);
ciftisave(outputdconncov,outputdconncovName,wbcommand);
ciftisave(outputrankdconncov,outputrankdconncovName,wbcommand);
end

