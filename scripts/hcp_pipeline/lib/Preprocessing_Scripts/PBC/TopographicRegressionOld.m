function [ output_args ] = TopographicRegressionOld(inputdtseriestxt,inputarea,inputareaII,inputaxisone,inputaxistwo,outputresultsName,outputregressorsName,outputTCSName,outputRegTCSName,ICAMaps,wbcommand,AxisOneOverRide,AxisTwoOverRide,outputaxisonecorrName,outputaxistwocorrName,numit,resultslocation)

fid = fopen(inputdtseriestxt);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};

inputdtseries=[];

for i=1:length(txtfileArray)
    dtseriesName = txtfileArray{i,1};
    
    dtseries=ciftiopen(dtseriesName,wbcommand);
    inputdtseries=[inputdtseries demean(dtseries.cdata')'];
end

inputarea=ciftiopen(inputarea,wbcommand);
if ~strcmp(inputareaII,'NONE')
    inputareaII=ciftiopen(inputareaII,wbcommand);
else
    inputareaII=inputarea;
end
inputaxisone=ciftiopen(inputaxisone,wbcommand);
inputaxistwo=ciftiopen(inputaxistwo,wbcommand);

if ~strcmp(ICAMaps,'NONE')
    ICAMaps=ciftiopen(ICAMaps,wbcommand);
end
    
if ~strcmp(AxisOneOverRide,'NONE')
    AxisOneOverRide=ciftiopen(AxisOneOverRide,wbcommand);
end

if ~strcmp(AxisTwoOverRide,'NONE')
    AxisTwoOverRide=ciftiopen(AxisTwoOverRide,wbcommand);
end


outputresults=inputaxisone;
outputregressors=inputaxisone;
outputTCS=dtseries;
outputRegTCS=dtseries;

%inputaxisone.cdata = (((abs(inputaxisone.cdata)-1)*-1).*inputarea.cdata);
%inputaxistwo.cdata=((inputaxistwo.cdata*2)-1).*inputarea.cdata;

Area=inputarea;
%Area.cdata=inputarea.cdata-inputareaII.cdata;
All=Area;
All.cdata=single(ones(size(Area.cdata,1),1));
Left=All;
Right=All;
Left.cdata(29696+1:end)=0;
Right.cdata(1:29696)=0;
Right.cdata(29696+1+29716:end)=0;
LeftArea=Area;
RightArea=Area;
LeftArea.cdata=Area.cdata.*Left.cdata;
RightArea.cdata=Area.cdata.*Right.cdata;
%2 3 10 22
%ICAMaps.cdata=ICAMaps.cdata(:,[1 4:9 11:21 23:end]);
for i=0:numit
Npolar=3;
Regressors(:,1)=sin((pi/2).*(((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata)).*Area.cdata)); %180
Regressors(:,2)=sin((pi/2).*((abs((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata))-1).*((RightArea.cdata*-1)+(LeftArea.cdata*1)).*Area.cdata)); %180
Regressors(:,3)=sin((pi/2).*(((((abs((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata))-1)*-1)*2)-1).*Area.cdata)); %90
%Regressors(:,4)=(cos((atan2(((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata)),(abs((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata))-1).*((RightArea.cdata*-1)+(LeftArea.cdata*1))))*4).*Area.cdata); %45
%Regressors(:,5)=(cos((atan2(((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata)),(abs((((abs(inputaxisone.cdata)-1)*-1).*Area.cdata))-1).*((RightArea.cdata*-1)+(LeftArea.cdata*1))))*8).*Area.cdata); %45/2
%Npolar=8;
%N=Npolar;
%theta = ((inputaxisone.cdata+2).*(pi/2)).*Area.cdata;
%for n=0:(N-1)
%    Regressors(:,n+1)=(cos((theta-((2*pi*n)/N))*(N/4)).*(cos(theta-((2*pi*n)/N))>cos((2*pi)/N))).*Area.cdata;
%end
%Neccentricity=8;
%N=Neccentricity-2;
%dist=1-inputaxistwo.cdata;
%for n=0:(N+1)
%    Regressors(:,n+1+Npolar)=(cos((dist-(n/(N+1)))*(pi/(2*(N+1)))).*(dist>((n-1)/(N+1))).*(dist<((n+1)/(N+1)))).*Area.cdata;
%end
Neccentricity=4;
%Regressors(:,4)=((inputaxistwo.cdata>(5/6)).*Area.cdata)+(((inputaxistwo.cdata<(5/6)).*Area.cdata)*-1);

%%Regressors(:,3)=sin((pi/2).*(((abs((((abs(inputaxisone.cdata)-1)*-1).*inputarea.cdata))-1)*-1).*Area.cdata));
%%Regressors(:,4)=sin((pi/2).*(abs((((abs(inputaxisone.cdata)-1)*-1).*inputarea.cdata)).*Area.cdata));

Regressors(:,Npolar+1)=sin((pi/2).*(((1-(inputaxistwo.cdata.*2)).*(inputaxistwo.cdata<(1/2))).*Area.cdata)); 
Regressors(:,Npolar+2)=sin((pi/2).*(((1-((inputaxistwo.cdata-(1/2))*3)).*((inputaxistwo.cdata>(1/2)).*(inputaxistwo.cdata<(5/6))))+((inputaxistwo.cdata<(1/2)).*inputaxistwo.cdata.*2).*Area.cdata)); 
Regressors(:,Npolar+3)=sin((pi/2).*(((((inputaxistwo.cdata-(1/2))*3).*(inputaxistwo.cdata>(1/2)).*(inputaxistwo.cdata<(5/6)))+((1-((inputaxistwo.cdata-(5/6))*6)).*(inputaxistwo.cdata>(5/6)))).*Area.cdata)); 
Regressors(:,Npolar+4)=sin((pi/2).*((((inputaxistwo.cdata-(5/6))*6).*(inputaxistwo.cdata>(5/6))).*Area.cdata)); 
%Regressors(:,10)=((inputaxistwo.cdata>(5/6)).*Area.cdata)+(((inputaxistwo.cdata<(5/6)).*Area.cdata)*-1); 

%%Regressors(:,11)=((inputaxistwo.cdata<(5/6)).*Area.cdata);

Regressors(:,Npolar+Neccentricity+1)=Area.cdata;
  %if i>1
    %ICAMaps.cdata=demean(OutMaps(:,[12:end]));
    %AxisTwoOverRide.cdata=demean(normalise(OutMaps(:,5:7)),2);
  %else
    %Regressors(:,size(Regressors,2)+1)=All.cdata; 
  %end

%Regressors(:,2)=(inputaxisone.cdata*-1);
%Regressors(:,3)=(((((abs(inputaxisone.cdata)-1)*-1)*2)-1).*Area.cdata);
%Regressors(:,4)=(Regressors(:,3)*-1);
%Regressors(:,6)=(abs(inputaxisone.cdata)-1).*((RightArea.cdata*1)+(LeftArea.cdata*-1));
%Regressors(:,5)=(LeftArea.cdata+(RightArea.cdata*-1));
%Regressors(:,6)=((LeftArea.cdata*-1)+RightArea.cdata);

%Regressors(:,1)=(inputaxisone.cdata).*((normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata)>0);
%Regressors(:,2)=(inputaxisone.cdata*-1).*((normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata)>0);
%Regressors(:,3)=(((((abs(inputaxisone.cdata)-1)*-1)*2)-1).*Area.cdata).*((normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata)>0);
%Regressors(:,4)=(Regressors(:,3)*-1).*((normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata)>0);
%Regressors(:,5)=(LeftArea.cdata+(RightArea.cdata*-1)).*((normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata)>0);
%Regressors(:,6)=((LeftArea.cdata*-1)+RightArea.cdata).*((normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata)>0);
%Regressors(:,7)=(inputaxisone.cdata).*((normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata)>0);
%Regressors(:,8)=(inputaxisone.cdata*-1).*((normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata)>0);
%Regressors(:,9)=(((((abs(inputaxisone.cdata)-1)*-1)*2)-1).*Area.cdata).*((normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata)>0);
%Regressors(:,10)=(Regressors(:,9)*-1).*((normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata)>0);
%Regressors(:,11)=(LeftArea.cdata+(RightArea.cdata*-1)).*((normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata)>0);
%Regressors(:,12)=((LeftArea.cdata*-1)+RightArea.cdata).*((normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata)>0);
%Regressors(:,13)=(inputaxisone.cdata).*((normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata)>0);
%Regressors(:,14)=(inputaxisone.cdata*-1).*((normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata)>0);
%Regressors(:,15)=(((((abs(inputaxisone.cdata)-1)*-1)*2)-1).*Area.cdata).*((normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata)>0);
%Regressors(:,16)=(Regressors(:,15)*-1).*((normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata)>0);
%Regressors(:,17)=(LeftArea.cdata+(RightArea.cdata*-1)).*((normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata)>0);
%Regressors(:,18)=((LeftArea.cdata*-1)+RightArea.cdata).*((normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata)>0);

%Regressors(:,7)=inputaxistwo.cdata;
%Regressors(:,8)=((((abs(inputaxistwo.cdata)-1)*2)*-1)-1).*Area.cdata;
%Regressors(:,9)=inputaxistwo.cdata*-1;
%%Regressors(:,9)=(((inputaxistwo.cdata.*2).*(((inputaxistwo.cdata.*2)<=2).*((inputaxistwo.cdata.*2)>=1)))-1).*(((inputaxistwo.cdata.*2)<=2).*((inputaxistwo.cdata.*2)>=1));
%%Regressors(:,10)=((abs((((inputaxistwo.cdata.*2).*(((inputaxistwo.cdata.*2)<=2).*((inputaxistwo.cdata.*2)>=0)))-1).*(((inputaxistwo.cdata.*2)<=2).*((inputaxistwo.cdata.*2)>=0)))-1).*(((inputaxistwo.cdata.*2)<=2).*((inputaxistwo.cdata.*2)>=0)))*-1;
%%Regressors(:,11)=(((abs((((inputaxistwo.cdata.*2).*(((inputaxistwo.cdata.*2)<=1).*((inputaxistwo.cdata.*2)>=-1)))-0).*(((inputaxistwo.cdata.*2)<=1).*((inputaxistwo.cdata.*2)>=-1)))-1).*(((inputaxistwo.cdata.*2)<=1).*((inputaxistwo.cdata.*2)>=-1)))*-1).*Area.cdata;
%%Regressors(:,12)=((abs((((inputaxistwo.cdata.*2).*(((inputaxistwo.cdata.*2)<=0).*((inputaxistwo.cdata.*2)>=-2)))+1).*(((inputaxistwo.cdata.*2)<=0).*((inputaxistwo.cdata.*2)>=-2)))-1).*(((inputaxistwo.cdata.*2)<=0).*((inputaxistwo.cdata.*2)>=-2)))*-1;

%%Regressors(:,13)=((((inputaxistwo.cdata.*2).*(((inputaxistwo.cdata.*2)<=-1).*((inputaxistwo.cdata.*2)>=-2)))+1).*(((inputaxistwo.cdata.*2)<=-1).*((inputaxistwo.cdata.*2)>=-2)))*-1;
%Regressors(:,7)=Area.cdata;
%Regressors(:,8)=Regressors(:,7)*-1;
%Regressors(:,9)=Left.cdata+Right.cdata*-1;
%Regressors(:,10)=Left.cdata*-1+Right.cdata;
%Regressors(:,5)=normalise(AxisTwoOverRide.cdata(:,1)).*Area.cdata;
%Regressors(:,6)=normalise(AxisTwoOverRide.cdata(:,2)).*Area.cdata;
%Regressors(:,7)=normalise(AxisTwoOverRide.cdata(:,3)).*Area.cdata;
%Regressors(:,10)=Area.cdata;
%Regressors(:,11)=Area.cdata*-1;

%Regressors(:,11+1:11+size(ICAMaps.cdata,2))=ICAMaps.cdata;

%Masks=single(zeros(size(ICAMaps.cdata,1),size(ICAMaps.cdata,2)));

%for i=1:size(ICAMaps.cdata,2)
%    if i==2 || i==3 || i==6
%        Masks(:,i)=logical(Area.cdata);
%    else
%        Masks(:,i)=logical(All.cdata);
%    end
%end

%Regressors(:,11+1:11+size(ICAMaps.cdata,2))=ICAMaps.cdata.*Masks;
%Regressors(:,11+1:11+size(ICAMaps.cdata,2))=ICAMaps.cdata;
%Regressors(:,11+1:11+size(ICAMaps.cdata,2))=ICAMaps.cdata(:,[1:end]).*repmat((Area.cdata-1)*-1,1,size(ICAMaps.cdata,2));
if i>1
    %Regressors(:,Npolar+Neccentricity+1+1:Npolar+Neccentricity+1+size(ICAMaps.cdata,2))=ICAMaps.cdata(:,1:size(ICAMaps.cdata,2)).*repmat((Area.cdata-1)*-1,1,size(ICAMaps.cdata,2));
    Regressors(:,Npolar+Neccentricity+1+1:Npolar+Neccentricity+1+size(ICAMaps.cdata,2))=ICAMaps.cdata(:,1:size(ICAMaps.cdata,2));
end
%if mod(i,5) == 0
    %Regressors(:,size(Regressors,2)+1)=All.cdata; 
%end
%Regressors(:,11+1:11+size(ICAMaps.cdata,2))=ICAMaps.cdata(:,[1:21 22 23:end]);
%Regressors(:,11+size(ICAMaps.cdata,2)+0)=Area.cdata-(inputareaII.cdata*2);
%Regressors(:,11+size(ICAMaps.cdata,2)+1)=Regressors(:,14+size(ICAMaps.cdata,2)+0)*-1;
%Regressors(:,size(Regressors,2)+1)=All.cdata;
%Regressors(:,size(Regressors,2)+1)=All.cdata*-1;
range=[1:size(Regressors,2)];
size(Regressors(:,range),2)
rank(Regressors(:,range))
cond(Regressors(:,range))
%RegressorTCS=(pinv(Regressors)*inputdtseries)';
RegressorTCS=demean((pinv(demean(Regressors))*demean(inputdtseries))');

%OutMaps = ((pinv(RegressorTCS) * inputdtseries'))';
OutMaps = ((pinv(RegressorTCS) * demean(inputdtseries')))';

if i>0
ReconTCS=(RegressorTCS(:,[1:Npolar+Neccentricity+1]) * OutMaps(:,[1:Npolar+Neccentricity+1])')';
RegTCS=inputdtseries-ReconTCS;

[icasig, A, W] = fastica(RegTCS','approach','symm','g','pow3','lastEig',i,'numOfIC',i,'displayMode','off');

ICAMaps.cdata=icasig';
    
%Regressors(:,Npolar+Neccentricity+1+1:Npolar+Neccentricity+1+size(ICAMaps.cdata,2))=ICAMaps.cdata(:,1:size(ICAMaps.cdata,2)).*repmat((Area.cdata-1)*-1,1,size(ICAMaps.cdata,2));
Regressors(:,Npolar+Neccentricity+1+1:Npolar+Neccentricity+1+size(ICAMaps.cdata,2))=ICAMaps.cdata(:,1:size(ICAMaps.cdata,2));
range=[1:size(Regressors,2)];
size(Regressors(:,range),2)
rank(Regressors(:,range))
cond(Regressors(:,range))
%RegressorTCS=(pinv(Regressors)*inputdtseries)';
RegressorTCS=demean((pinv(demean(Regressors))*demean(inputdtseries))');

OutMaps = ((pinv(RegressorTCS) * inputdtseries'))';
end

%for i=1:10
%    Regressors=normalise(OutMaps);
%    Regressors(:,1:11)=Regressors(:,1:11).*repmat(Area.cdata,1,11);
%    Regressors(:,12:end)=Regressors(:,12:end).*repmat((Area.cdata-1)*-1,1,size(ICAMaps.cdata,2));
%    RegressorTCS=(pinv(Regressors)*demean(inputdtseries))';

%    OutMaps = ((pinv(RegressorTCS) * demean(inputdtseries')))';
    
%end    

outputresults.cdata=OutMaps;
%outputregressors.cdata=Regressors;
outputregressors.cdata=demean(Regressors);

%outputTCS.cdata=(RegressorTCS(:,[1:1:10 12 15 26]) * OutMaps(:,[1:1:10 12 15 26])')';
%outputTCS.cdata=(RegressorTCS(:,[1:8 11:13 37:38]) * OutMaps(:,[1:8 11:13 37:38])')';
%outputTCS.cdata=(RegressorTCS(:,[1:11]) * OutMaps(:,[1:11])')';
outputTCS.cdata=(RegressorTCS(:,[1:Npolar+Neccentricity+1]) * OutMaps(:,[1:Npolar+Neccentricity+1])')';
%outputTCS.cdata=(RegressorTCS(:,[1:8 12 13 16]) * OutMaps(:,[1:8 12 13 16])')';
%outputTCS.cdata=(RegressorTCS * OutMaps')';

outputRegTCS.cdata=inputdtseries-outputTCS.cdata;

outputaxisonecorr=inputaxisone;
outputaxistwocorr=inputaxistwo;
ind=find(inputareaII.cdata>0);
[corr p]=paircorr_mod(outputTCS.cdata',outputTCS.cdata(inputareaII.cdata>0,:)');
[outmaxr outmaxindcorr]=max(corr,[],2);
outputaxisonecorr.cdata=inputaxisone.cdata(ind(outmaxindcorr));
outputaxistwocorr.cdata=inputaxistwo.cdata(ind(outmaxindcorr));

ciftisavereset(outputresults,[outputresultsName '_' num2str(i) '.dscalar.nii'],wbcommand);
ciftisavereset(outputregressors,[outputregressorsName '_' num2str(i) '.dscalar.nii'],wbcommand);
ciftisave(outputaxisonecorr,[outputaxisonecorrName '_' num2str(i) '.dscalar.nii'],wbcommand);
ciftisave(outputaxistwocorr,[outputaxistwocorrName '_' num2str(i) '.dscalar.nii'],wbcommand);
unix([resultslocation '/' num2str(i) '.sh']);
end

%ciftisavereset(outputTCS,outputTCSName,wbcommand);
%ciftisavereset(outputRegTCS,outputRegTCSName,wbcommand);

end

