function [ output_args ] = ICAHack(Input,Output,YS,ZS,TR,wbcommand)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here

cts = ciftiopen(Input,wbcommand);
cts = cts.cdata;
%TR=1.37;
%YS=10; 
%ZS=10; 

XS=ceil(size(cts,1)/(YS*ZS)); zeroS=(XS*YS*ZS)-size(cts,1); TS=size(cts,2);
system(sprintf(['export FSLOUTPUTTYPE=NIFTI_PAIR; LD_LIBRARY_PATH=/usr/lib/fsl/4.1 ;fslcreatehd %d %d %d %d 1 1 1 %f 0 0 0 16 ' Output '.hdr'],XS,YS,ZS,TS,TR));
fp=fopen([Output '.img'],'w');  fwrite(fp,vertcat(cts,zeros(zeroS,TS)),'float');  fclose(fp);
system(sprintf(['export FSLOUTPUTTYPE=NIFTI_PAIR; LD_LIBRARY_PATH=/usr/lib/fsl/4.1 ;fslcreatehd %d %d %d %d 1 1 1 %f 0 0 0 16 ' Output 'm.hdr'],XS,YS,ZS,1,1));
fp=fopen([Output 'm.img'],'w');  fwrite(fp,vertcat(ones(length(cts),1),zeros(zeroS,1)),'float');  fclose(fp);

end

