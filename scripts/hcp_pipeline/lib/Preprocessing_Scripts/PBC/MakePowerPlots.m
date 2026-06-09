function [ output_args ] = MakePowerPlots(Subject,fMRIName,ProcSTRING,dtseriesName,motionparameters,TR,hp,wbcommand,ROIsName)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
i=1;
j=1;
stage=1;
numsubs=1;
dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
dtseries.cdata = demean(dtseries.cdata')'./10;
dmat = load([ROIsName '_dmat.txt']);
xyz = load([ROIsName '_coords.txt']);
nodenames = load([ROIsName '_names.txt']);
unix(['cp ' ROIsName '.dtseries.nii ' dtseriesName '_ROIs.dtseries.nii']);
ROIs = ciftiopen([dtseriesName '_ROIs.dtseries.nii'],wbcommand);
unix(['rm ' dtseriesName '_ROIs.dtseries.nii']);
confounds=load([motionparameters '.txt']);


QC(i).vcnum=Subject;
QC(i).TR=TR;
QC(i).TRskip=0;
QC(i).restruns=1;
QC(i).GLMMASK=logical(ones(size(dtseries.cdata(:,1)))); 
QC(i).GMMASK=logical(ones(size(dtseries.cdata(:,1))));
QC(i).WBMASK=logical(ones(size(dtseries.cdata(:,1))));
QC(i).tt = logical(ones(size(dtseries.cdata(1,:))))';
QC(i).tmask = logical(ones(size(dtseries.cdata(1,:))))';

QC(i).GMtcs(:,:,stage)=dtseries.cdata;
QC(i).tc(:,:,stage)=gettcs(ROIs.cdata,dtseries.cdata);

[rmstotal rmstrans rmsrot rmscol mvm] = rdat_calculations(confounds(:,1:6),QC(i).TRskip,50);
[drmstotal drmstrans drmsrot drmscol ddt_mvm] = rdat_calculations(confounds(:,7:12),QC(i).TRskip,50);
FD=(sum(abs(ddt_mvm),2));

%Need 2000s hp of movement parameters here%
save_avw(reshape(confounds',size(confounds,2),1,1,size(confounds,1)),[motionparameters '_temp'],'f',[1 1 1 TR]);
system(sprintf(['fslmaths ' motionparameters '_temp -bptf %f -1 ' motionparameters '_temp'],0.5*hp/TR));
confounds=reshape(read_avw([motionparameters '_temp']),size(confounds,2),size(confounds,1))';
unix(['rm ' motionparameters '_temp.nii.gz']);

mvm_detrend=confounds(:,1:6);
ddt_mvm_detrend=confounds(:,7:12);

QC(i).MVM=mvm;
QC(i).ddtMVM=ddt_mvm;
QC(i).DTMVM=mvm_detrend;
QC(i).ddtDTMVM=ddt_mvm_detrend;
QC(i).FD=FD;
    
QC(i).MVMrms=array_calc_rms(QC(i).MVM);
QC(i).DTMVMrms=array_calc_rms(QC(i).DTMVM);
QC(i).FDbar=mean(QC(i).FD);

QC(i).GMtcs(:,:,stage) = dtseries.cdata;
tempimg = dtseries.cdata;
QC(i).MEAN_GLM(:,stage)=mean(tempimg(QC(i).GLMMASK,:))';
QC(i).SD_GLM(:,stage)=std(tempimg(QC(i).GLMMASK,:))';
QC(i).SDbar_GLM(:,stage)=mean(QC(i).SD_GLM(:,stage));

difftempimg=diff(dtseries.cdata')';
difftempimg=[zeros(size(difftempimg,1),1) difftempimg];

[jnk tempDV]=array_calc_rms(difftempimg(QC(i).GLMMASK,:)); jnk
QC(i).DV_GLM(:,stage)=tempDV'; clear tempDV

QC(i).DVbar_GLM(stage)=mean(QC(i).DV_GLM(:,stage));

QC(i).MEAN_GM(:,stage)=mean(tempimg(QC(i).GMMASK,:))';
QC(i).MEAN_WB(:,stage)=mean(tempimg(QC(i).WBMASK,:))';
    
QC(i).SD_GM(:,stage)=std(tempimg(QC(i).GMMASK,:))';
QC(i).SD_WB(:,stage)=std(tempimg(QC(i).WBMASK,:))';
    
QC(i).SDbar_GM(:,stage)=mean(QC(i).SD_GM(:,stage));
QC(i).SDbar_WB(:,stage)=mean(QC(i).SD_WB(:,stage));
    
[jnk tempDV]=array_calc_rms(difftempimg(QC(i).GMMASK,:));
QC(i).DV_GM(:,stage)=tempDV'; clear tempDV
[jnk tempDV]=array_calc_rms(difftempimg(QC(i).WBMASK,:)); clear difftempimg
QC(i).DV_WB(:,stage)=tempDV'; clear tempDV
    
QC(i).DVbar_GM(stage)=mean(QC(i).DV_GM(:,stage));
QC(i).DVbar_WB(stage)=mean(QC(i).DV_WB(:,stage));

%Slide 23 movment, FD, DVARS, SD, Global SIgnal
            tt=~~QC(i).tt;
            

            
            clf;

            linwid=2;
            subplot(4,1,1);
            plot(QC(i).DTMVM(tt,1),'-','color',[185 185 215]/255,'linewidth',linwid);
            title(['Subject: ' Subject '. Run: ' fMRIName '. Processing Stage: ' ProcSTRING '.']);

            hold on;
            plot(QC(i).DTMVM(tt,2),'-','color',[215 185 128]/255,'linewidth',linwid);
            plot(QC(i).DTMVM(tt,3),'-','color',[215 128 128]/255,'linewidth',linwid);
            plot(QC(i).DTMVM(tt,4),':','color',[185 185 215]/255,'linewidth',linwid);
            plot(QC(i).DTMVM(tt,5),':','color',[215 185 128]/255,'linewidth',linwid);
            plot(QC(i).DTMVM(tt,6),':','color',[215 128 128]/255,'linewidth',linwid);
            hold off;
            ylim([-1 1]);
            xlim([0 size(QC(i).DTMVM(tt,2),1)]);
            ylabel('XYZPYR');
            %vline(QC(i).ttrunborders(:,3),'k');
            
            subplot(4,1,2);
            plot(QC(i).FD(tt),'-','color',[255 0 0]/255,'linewidth',linwid);
            hold on;
            plot(sum(abs(QC(i).DTMVM(tt,1:3)),2),'-.','color',[128 0 0]/255,'linewidth',1);
            plot(sum(abs(QC(i).DTMVM(tt,4:6)),2),':','color',[128 0 0]/255,'linewidth',1);
            hold off;
            ylim([0 2]);
            xlim([0 size(QC(i).DTMVM(tt,2),1)]);
            ylabel('FD tr rot');
            %vline(QC(i).ttrunborders(:,3),'k');
            
            subplot(4,1,3);
            plot(QC(i).DV_GLM(tt,stage),'-','color',[0 0 255]/255,'linewidth',2);
            %             hold on;
            %             plot(QC(i).DV_GM(tt,2),'-','color',[0 128 0]/255,'linewidth',1);
            %             hold off;
            ylim([0 50]);
            xlim([0 size(QC(i).DTMVM(tt,1),1)]);
            ylabel('DV');
            %vline(QC(i).ttrunborders(:,3),'k');
            
            subplot(4,1,4);
            hold on;
            plot(QC(i).MEAN_GLM(tt,stage),'-','color',[0 0 0]/255,'linewidth',linwid);
            
            
            %                         plot(QC(i).GM(tt,2),'-','color',[0 128 0]/255,'linewidth',linwid);
            %                         plot(QC(i).SD_GM(tt,2),'-','color',[0 128 0]/255,'linewidth',linwid);
            %                         plot(QC(i).MEAN_WM(tt,2),'-','color',[128 0 255]/255,'linewidth',1);
            %                         plot(QC(i).MEAN_CSF(tt,2),':','color',[255 128 0]/255,'linewidth',1);
            plot(QC(i).MEAN_GLM(tt,stage),'-','color',[0 0 0]/255,'linewidth',linwid);
            plot(QC(i).SD_GLM(tt,stage),'-','color',[0 128 0]/255,'linewidth',linwid);
            hold off;
            ylim([-20 40]);
            xlim([0 size(QC(i).DTMVM(tt,1),1)]);
            ylabel('signal SD');
            box('on')
            %vline(QC(i).ttrunborders(:,3),'k');
            
            %saveas(gcf,['PANELS/Methods1_' num2str(i) '_' QC(i).vcnum '.tiff'],'tiff');
            title(['Subject: ' Subject '. Run: ' fMRIName '. Processing Stage: ' ProcSTRING '.']);

savefig([dtseriesName '_PowerPlot1'],gcf,'-r300','png','-rgb');            
            
            %Slide 28
            linwid=2;
            clf;
            
            subplot(10,1,1:2);
            plot(QC(i).FD(tt),'-','color',[255 0 0]/255,'linewidth',linwid);
            title(['Subject: ' Subject '. Run: ' fMRIName '. Processing Stage: ' ProcSTRING '.']);
            hold on;
            plot(sum(abs(QC(i).DTMVM(tt,1:3)),2),'-.','color',[128 0 0]/255,'linewidth',1);
            plot(sum(abs(QC(i).DTMVM(tt,4:6)),2),':','color',[128 0 0]/255,'linewidth',1);
            hold off;
            ylim([0 2]);
            xlim([0 size(QC(i).DTMVM(tt,2),1)]);
            ylabel('FD tr rot');
            set(gca,'xticklabel','');
            %vline(QC(i).ttrunborders(:,3),'k');
            
            subplot(10,1,3:4);
            [a h1 h2]=plotyy(1:nnz(tt),QC(i).DV_GLM(tt,stage),1:nnz(tt),QC(i).MEAN_GLM(tt,stage));
            set(h1,'color',[0 0 255]/255,'linewidth',linwid);
            set(a(1),'ylim',[0 100],'ycolor',[0 0 255]/255,'YaxisLocation','left','box','off','xlim',[0 nnz(tt)],'ytick',[0:50:100],'xticklabel','');
            
            axis(a(2));
            hold(a(2),'on');
            h6=plot(a(2),QC(i).SD_GLM(tt,stage),'-','color',[128 128 128]/255,'linewidth',linwid);
            %             h7=plot(a(2),QC(i).WM(tt,2),'-.','color',[128 0 255]/255,'linewidth',1);
            %             h8=plot(a(2),QC(i).CSF(tt,2),':','color',[255 128 0]/255,'linewidth',1);
            set(h2,'color',[0 0 0]/255,'linewidth',linwid);
            set(a(2),'ylim',[-50 50],'ycolor',[0 0 1],'xaxislocation','top','xticklabel','','xlim',[0 nnz(tt)],'ytick',[-50:50:50]);
            hold(a(2),'off');
            %vline(QC(i).ttrunborders(:,3),'k');
            ylabel('DV GS SD')  %WM CSF')
            
            subplot(10,1,5:8);
            imagesc(QC(i).GMtcs(:,tt,stage),[-20 20]); colormap(gray);
            set(gca,'xticklabel','','yticklabel','')
            %subplot(10,1,9:10);
            %imagesc([QC(i).WMtcs(:,tt,stage);QC(i).CSFtcs(:,tt,stage)],[-20 20]);
            %set(gca,'yticklabel','')
            %ylabel('WM CSF');
            


savefig([dtseriesName '_PowerPlot2'],gcf,'-r300','png','-rgb');            


        linwid=2;
        dotmsize=5;
        smthmsize=5;
        clf;
        
        clrs(1,:)=[255 0 0]/255;
        clrs(2,:)=[0 185 215]/255;
        clrs(3,:)=[0 255 0]/255;
        clrs(4,:)=[255 0 255]/255;
        
        darkclrs(1,:)=[128 0 0]/255;
        darkclrs(2,:)=[0 0 255]/255;
        darkclrs(3,:)=[0 128 0]/255;
        darkclrs(4,:)=[128 0 128]/255;
        
        %for i=numsubs % kids only
            
            tt=~~QC(i).tt;
            
            % create temporal masks based on several QC factors
            QC(i).mask(:,1)=QC(i).FD<.2 & QC(i).tmask>0;
            %QC(i).mask(:,2)=QC(i).DV_GM(:,stage)<2.5 & QC(i).tmask>0;
            %QC(i).mask(:,3)=(QC(i).SD_GM(:,stage)<15) & QC(i).tmask>0;
            %QC(i).mask(:,4)=(QC(i).SD_GM(:,stage)<5) & QC(i).tmask>0;
            
            %t1=QC(i).mask(:,1) & QC(i).mask(:,2);
            %t2=QC(i).mask(:,1) & QC(i).mask(:,2) & QC(i).mask(:,3) & QC(i).mask(:,4);
            
            %QC(i).mask(:,3)= t1;
            %QC(i).mask(:,4)= t2;
            
            %             QC(i).mask(:,3)=~(~(QC(i).SD_GM(:,2)<15) | ~(QC(i).mask(:,2))); % also SD less than 15
            %             QC(i).mask(:,4)=~(~(QC(i).FD<.2) | ~(QC(i).mask(:,2))); % or also FD less than .2
            %for j=1:4 % random equivalents
                QC(i).rmask(:,j)=logical(rmaskmaker(QC(i).tmask,QC(i).mask(:,j)));
            %end
            
            % figure out how much data is left
            QC(i).maskframes=sum(QC(i).mask);
            QC(i).maskstartframes=repmat(nnz(tt),[1 4]);
            QC(i).maskpropleft=QC(i).maskframes./QC(i).maskstartframes;
            
            % calculate the corresponding correlations
            startcorr(:,:,i)=corrcoef(QC(i).tc(tt,:,end));
            %for j=1:4
                maskcorr(:,:,i,j)=corrcoef(QC(i).tc(QC(i).mask(:,j),:,stage));
                rmaskcorr(:,:,i,j)=corrcoef(QC(i).tc(QC(i).rmask(:,j),:,stage));
            %end
        %end
        
        % calculate within-subject deltar
        winsub_diff_maskcorr=maskcorr-repmat(startcorr,[1 1 1 1]);
        winsub_diff_rmaskcorr=rmaskcorr-repmat(startcorr,[1 1 1 1]);
        
        % select which subjects qualify for reporting
        %for i=numsubs
            numleft(i,:)=QC(i).maskframes;
            propleft(i,:)=QC(i).maskpropleft;
        %end
        
        % this will mask which subjects can contribute at each tmask
        usedsubs=numleft>125 & propleft > .1;
        
        % calculate mean correlation matrices for reporting
        allsub_origcorr=tanh(mean(atanh(startcorr(:,:,:)),3)); % original correlations of all subjects
        
        % these comparisons have unique starting correlation matrices for
        % each set of tmasks since different subjects are included - a
        % different "baseline" so to speak!
        %for j=1:4
            usedsub_origcorr(:,:,j)=tanh(mean(atanh(startcorr(:,:,usedsubs(:,j))),3)); % original correlations of tmask qualifying subjects
            usedsub_scrubcorr(:,:,j)=tanh(mean(atanh(maskcorr(:,:,usedsubs(:,j),j)),3)); % scrubbed correlations of tmask qualifying subjects
            usedsub_rscrubcorr(:,:,j)=tanh(mean(atanh(rmaskcorr(:,:,usedsubs(:,j),j)),3)); % random correlations of tmask qualifying subjects
            usedsub_within_deltar(:,:,j)=tanh(mean(atanh(winsub_diff_maskcorr(:,:,usedsubs(:,j),j)),3)); % within deltar in qualifying
            usedsub_within_rdeltar(:,:,j)=tanh(mean(atanh(winsub_diff_rmaskcorr(:,:,usedsubs(:,j),j)),3)); % within random deltar in qualifying
            
            allsub_popdeltar(:,:,j)=usedsub_scrubcorr(:,:,j)-allsub_origcorr;
            allsub_rpopdeltar(:,:,j)=usedsub_rscrubcorr(:,:,j)-allsub_origcorr;
        %end
        usedsub_popdeltar=usedsub_scrubcorr-usedsub_origcorr;
        usedsub_rpopdeltar=usedsub_rscrubcorr-usedsub_origcorr;
        
        
        % create smoothing curves for the deltar plots
        %for j=1:4
            xdat=dmat(:);
            
            % always comparing
            ydat=usedsub_within_deltar(:,:,j);
            sortdat=sortrows([xdat ydat(:)]);
            sortdat(sortdat(:,1)==0,:)=[];
            [ysort]=smooth(sortdat(:,2),1000);
            usedsub_within_deltar_smooth(:,j)=ysort;
            
            ydat=usedsub_within_rdeltar(:,:,j);
            sortdat=sortrows([xdat ydat(:)]);
            sortdat(sortdat(:,1)==0,:)=[];
            [ysort]=smooth(sortdat(:,2),1000);
            usedsub_within_rdeltar_smooth(:,j)=ysort;
            
            ydat=usedsub_popdeltar(:,:,j);
            sortdat=sortrows([xdat ydat(:)]);
            sortdat(sortdat(:,1)==0,:)=[];
            [ysort]=smooth(sortdat(:,2),1000);
            usedsub_popdeltar_smooth(:,j)=ysort;
            
            ydat=usedsub_rpopdeltar(:,:,j);
            sortdat=sortrows([xdat ydat(:)]);
            sortdat(sortdat(:,1)==0,:)=[];
            [ysort]=smooth(sortdat(:,2),1000);
            usedsub_rpopdeltar_smooth(:,j)=ysort;
            
            ydat=allsub_popdeltar(:,:,j);
            sortdat=sortrows([xdat ydat(:)]);
            sortdat(sortdat(:,1)==0,:)=[];
            [ysort]=smooth(sortdat(:,2),1000);
            allsub_popdeltar_smooth(:,j)=ysort;
            
            ydat=allsub_rpopdeltar(:,:,j);
            sortdat=sortrows([xdat ydat(:)]);
            sortdat(sortdat(:,1)==0,:)=[];
            [ysort]=smooth(sortdat(:,2),1000);
            allsub_rpopdeltar_smooth(:,j)=ysort;
            
            dmat_smooth=smooth(sortdat(:,1),1000);
        %end
        
        
        %clf;
        %for j=1:4
            %subplot(2,2,j);
            %hold on;
            %plot(dmat,usedsub_within_deltar(:,:,j),'.','color',clrs(j,:));
            %plot(dmat,usedsub_within_rdeltar(:,:,j),'.','color',[0 0 0]/255);
            %plot(dmat_smooth,usedsub_within_deltar_smooth(:,j),'.','color',darkclrs(j,:));
            %hold off;
            %ylim([-.1 .1]); hline(0,'k');
            %ylabel('withinsub deltar');
        %end
        %saveas(gcf,['PANELS/Main3right_USEDSUBpanels.tiff'],'tiff');
        
        clf;
        %for j=1:4
            %subplot(2,2,j);
            hold on;
            plot(dmat,allsub_popdeltar(:,:,j),'.','color',clrs(j,:));
            plot(dmat,allsub_rpopdeltar(:,:,j),'.','color',[0 0 0]/255);
            plot(dmat_smooth,allsub_popdeltar_smooth(:,j),'.','color',darkclrs(j,:));
            plot(dmat_smooth,allsub_rpopdeltar_smooth(:,j),'.','color',[60 60 60]/255);
            hold off;
            ylim([-.1 .1]); hline(0,'k');
            ylabel('withinsub deltar');
        %end
        %saveas(gcf,['PANELS/Main3right_ALLSUBpanels.tiff'],'tiff');

savefig([dtseriesName '_PowerPlot3'],gcf,'-r300','png','-rgb');  
%saveas(gcf,[dtseriesName '_PowerPlot3.tiff'],'tiff');

        for k=1:3
            for j=1:numel(nodenames)
                for I=1:numel(nodenames)
                    xyzproj(I,j,k)=xyz(I,k)-xyz(j,k);
                end
            end
        end
        xyzproj=abs(xyzproj);
        
        % create masks for different lengths of correlations
        distbins=[10:20:150];
        
        % Euclidean distance bins
        for l=2:numel(distbins)
            distmask(:,:,l)=logical((dmat>=distbins(l-1) & dmat<distbins(l)));
            xprojmask(:,:,l)=logical((xyzproj(:,:,1)>=distbins(l-1) & xyzproj(:,:,1)<distbins(l)));
            yprojmask(:,:,l)=logical((xyzproj(:,:,2)>=distbins(l-1) & xyzproj(:,:,2)<distbins(l)));
            zprojmask(:,:,l)=logical((xyzproj(:,:,3)>=distbins(l-1) & xyzproj(:,:,3)<distbins(l)));
        end
        
        xyzproj=abs(xyzproj);
        
        rlims=[-.2 .2];
        boxsize=175; % boxcars of 50 frames at a time
        distarray = [3]; % looking at 30-50mm distance as most sensitive
        stagearray=[1]; % 2 3 4 6 zmdt resid bp g7
        subarray=[1]; % subjects
        distdim=3;
        randomreps=100;
        
        % optimize speed: initialize large arrays
        %for i=subarray
            QC(i).FDstartcorr=NaN([max(distarray) max(stagearray)]);
            QC(i).FDboxvals=NaN([nnz(QC(i).tmask) max(distarray) max(stagearray)]);
            QC(i).FDboxvals_h=QC(i).FDboxvals;
            QC(i).FDboxvals_p=QC(i).FDboxvals;
            
            QC(i).Rstartcorr=NaN([max(distarray) max(stagearray) randomreps]);
            QC(i).Rboxvals=NaN([nnz(QC(i).tmask) max(distarray) max(stagearray) randomreps]);
            QC(i).Rboxvals_h=QC(i).Rboxvals;
            QC(i).Rboxvals_p=QC(i).Rboxvals;
            
            %QC(i).DVstartcorr=NaN([max(distarray) max(stagearray)]);
            %QC(i).DVboxvals=NaN([nnz(QC(i).tmask) max(distarray) max(stagearray)]);
            %QC(i).DVboxvals_h=QC(i).DVboxvals;
            %QC(i).DVboxvals_p=QC(i).DVboxvals;
            
            %QC(i).SDstartcorr=NaN([max(distarray) max(stagearray)]);
            %QC(i).SDboxvals=NaN([nnz(QC(i).tmask) max(distarray) max(stagearray)]);
            %QC(i).SDboxvals_h=QC(i).SDboxvals;
            %QC(i).SDboxvals_p=QC(i).SDboxvals;
        %end
        
        %for stage=stagearray
            
            switch stage
                %case 2
                    %tcstage=2;
                    %DVbins=0:2.5:50;
                    %SDbins=0:2.5:50;
                %case 3
                    %tcstage=3;
                    %DVbins=0:2.5:50;
                    %SDbins=0:2.5:50;
                %case 4
                    %tcstage=4;
                    %DVbins=0:0.25:10;
                    %SDbins=0:1:30;
                %case 6
                    %tcstage=6;
                    %DVbins=0:0.25:10;
                    %SDbins=0:.5:15;
                case 1
                    tcstage=1;
                    DVbins=0:0.25:10;
                    SDbins=0:.5:15;

            end
            FDbins=0:.05:2;
            
            %for i=subarray
                %fprintf('Subject %d\n',i);
                
                % calculate the sliding boxcars
                tt=logical(QC(i).tmask);
                [ QC(i).FDstartcorr(:,stage) QC(i).FDboxvals(:,:,stage) QC(i).FDboxvals_h(:,:,stage) QC(i).FDboxvals_p(:,:,stage) QC(i).FDboxindex(:,1) ]=slider(QC(i).FD,boxsize,QC(i).tc(:,:,tcstage),tt,distmask,distarray);
                %[ QC(i).DVstartcorr(:,stage) QC(i).DVboxvals(:,:,stage) QC(i).DVboxvals_h(:,:,stage) QC(i).DVboxvals_p(:,:,stage) QC(i).DVboxindex(:,stage) ]=slider(QC(i).DV_GM(:,stage),boxsize,QC(i).tc(:,:,tcstage),tt,distmask,distarray);
                %[ QC(i).SDstartcorr(:,stage) QC(i).SDboxvals(:,:,stage) QC(i).SDboxvals_h(:,:,stage) QC(i).SDboxvals_p(:,:,stage) QC(i).SDboxindex(:,stage) ]=slider(QC(i).SD_GM(:,stage),boxsize,QC(i).tc(:,:,tcstage),tt,distmask,distarray);
                for m=1:randomreps
                    a=rand(numel(tt),1);
                    [junk a]=sort(a);
                    a=a/max(a);
                    [QC(i).Rstartcorr(:,stage,m) QC(i).Rboxvals(:,:,stage,m) QC(i).Rboxvals_h(:,:,stage,m) QC(i).Rboxvals_p(:,:,stage,m)]=slider(a,boxsize,QC(i).tc(:,:,tcstage),tt,distmask,distarray);
                end
                
                QC(i).FDboxvals_perc(:,:,stage)=sum(repmat(QC(i).FDboxvals(:,:,stage),[1 1 1 randomreps]) > QC(i).Rboxvals(:,:,stage,:),4)/randomreps;
                %QC(i).DVboxvals_perc(:,:,stage)=sum(repmat(QC(i).DVboxvals(:,:,stage),[1 1 1 randomreps]) > QC(i).Rboxvals(:,:,stage,:),4)/randomreps;
                %QC(i).SDboxvals_perc(:,:,stage)=sum(repmat(QC(i).SDboxvals(:,:,stage),[1 1 1 randomreps]) > QC(i).Rboxvals(:,:,stage,:),4)/randomreps;
                topval=.95;
                
                % plot the sliding boxcars
                clf;
                title(['Subject: ' Subject '. Run: ' fMRIName '. Processing Stage: ' ProcSTRING '.']);

                subplot(3,1,1);
                plot(QC(i).FDboxindex,QC(i).FDboxvals(:,distdim,stage),'r.'); ylim(rlims); xlim([FDbins(1) FDbins(end)]); hline(0,'k');
                hold on;
                for m=1:randomreps
                    plot(QC(i).FDboxindex,QC(i).Rboxvals(:,distdim,stage,m),'k.','markersize',1);
                end
                plot(QC(i).FDboxindex(QC(i).FDboxvals_perc(:,distdim,stage)>topval),QC(i).FDboxvals(QC(i).FDboxvals_perc(:,distdim,stage)>topval,distdim,stage),'g.'); ylim(rlims); xlim([FDbins(1) FDbins(end)]); hline(0,'k');
                hold off;
                
                %subplot(3,1,2);
                %plot(QC(i).DVboxindex(:,stage),QC(i).DVboxvals(:,distdim,stage),'r.'); ylim(rlims); xlim([DVbins(1) DVbins(end)]); hline(0,'k');
                %hold on;
                %for m=1:randomreps
                    %plot(QC(i).DVboxindex(:,stage),QC(i).Rboxvals(:,distdim,stage,m),'k.','markersize',1);
                %end
                %plot(QC(i).DVboxindex(QC(i).DVboxvals_perc(:,distdim,stage)>topval,stage),QC(i).DVboxvals(QC(i).DVboxvals_perc(:,distdim,stage)>topval,distdim,stage),'g.'); ylim(rlims); xlim([DVbins(1) DVbins(end)]); hline(0,'k');
                %hold off;
                
                %subplot(3,1,3);
                %plot(QC(i).SDboxindex(:,stage),QC(i).SDboxvals(:,distdim,stage),'r.'); ylim(rlims); xlim([SDbins(1) SDbins(end)]); hline(0,'k');
                %hold on;
                %for m=1:randomreps
                %    plot(QC(i).SDboxindex(:,stage),QC(i).Rboxvals(:,distdim,stage,m),'k.','markersize',1);
                %end
                %plot(QC(i).SDboxindex(QC(i).SDboxvals_perc(:,distdim,stage)>topval,stage),QC(i).SDboxvals(QC(i).SDboxvals_perc(:,distdim,stage)>topval,distdim,stage),'g.'); ylim(rlims); xlim([SDbins(1) SDbins(end)]); hline(0,'k');
                %hold off;
                
                %saveas(gcf,['PANELS/RANDEXP_' num2str(i) '_' QC(i).vcnum '_stage' num2str(stage) '.tiff'],'tiff');
                
            %end
            
            %clf;
            %subplot(3,1,2);
            %hold on;
            %for i=subarray
                %plot(QC(i).FDboxindex,QC(i).FDboxvals(:,distdim,stage),'r.','markersize',1);
                %plot(QC(i).FDboxindex(QC(i).FDboxvals_perc(:,distdim,stage)>topval),QC(i).FDboxvals(QC(i).FDboxvals_perc(:,distdim,stage)>topval,distdim,stage),'g.','markersize',1);
            %end
            %ylim(rlims); xlim([FDbins(1) FDbins(end)]); hline(0,'k');
            %hold off;
            %subplot(3,1,2);
            %hold on;
            %for i=subarray
            %    plot(QC(i).DVboxindex(:,stage),QC(i).DVboxvals(:,distdim,stage),'r.','markersize',1);
            %    plot(QC(i).DVboxindex(QC(i).DVboxvals_perc(:,distdim,stage)>topval,stage),QC(i).DVboxvals(QC(i).DVboxvals_perc(:,distdim,stage)>topval,distdim,stage),'g.','markersize',1);
            %end
            %ylim(rlims); xlim([DVbins(1) DVbins(end)]); hline(0,'k');
            %hold off;
            %subplot(3,1,3);
            %hold on;
            %for i=subarray
            %    plot(QC(i).SDboxindex(:,stage),QC(i).SDboxvals(:,distdim,stage),'r.','markersize',1);
            %    plot(QC(i).SDboxindex(QC(i).SDboxvals_perc(:,distdim,stage)>topval,stage),QC(i).SDboxvals(QC(i).SDboxvals_perc(:,distdim,stage)>topval,distdim,stage),'g.','markersize',1);
            %end
            %ylim(rlims); xlim([SDbins(1) SDbins(end)]); hline(0,'k');
            %hold off;
            %saveas(gcf,['PANELS/RANDEXP_stage' num2str(stage) '.tiff'],'tiff');
            
            
        %end

        %for k=1:3
            %for j=1:numel(nodenames)
                %for I=1:numel(nodenames)
                    %xyzproj(I,j,k)=xyz(I,k)-xyz(j,k);
                %end
            %end
        %end
        %xyzproj=abs(xyzproj);
        
        % create masks for different lengths of correlations
        %distbins=[10:20:150];
        
        % Euclidean distance bins
        %for l=2:numel(distbins)
            %distmask(:,:,l)=logical((dmat>=distbins(l-1) & dmat<distbins(l)));
            %xprojmask(:,:,l)=logical((xyzproj(:,:,1)>=distbins(l-1) & xyzproj(:,:,1)<distbins(l)));
            %yprojmask(:,:,l)=logical((xyzproj(:,:,2)>=distbins(l-1) & xyzproj(:,:,2)<distbins(l)));
            %zprojmask(:,:,l)=logical((xyzproj(:,:,3)>=distbins(l-1) & xyzproj(:,:,3)<distbins(l)));
        %end
        %xyzproj=abs(xyzproj);
        
        %rlims=[-.2 .2];
        %boxsize=500; % boxcars of 50 frames at a time
        %distarray = [3]; % looking at 30-50mm distance as most sensitive
        %stagearray=[1]; % 2 3 4 6 zmdt resid bp g7
        %subarray=[1]; % subjects
        %distdim=3;
        %randomreps=100;
        
        %for stage=stagearray
            
            %switch stage
                %case 2
                    %tcstage=2;
                    %DVbins=0:2.5:50;
                    %SDbins=0:2.5:50;
                    %rlims=[-.5 .5];
                %case 3
                    %tcstage=3;
                    %DVbins=0:2.5:50;
                    %SDbins=0:2.5:50;
                    %rlims=[-.2 .2];
                %case 4
                    %tcstage=4;
                    %DVbins=0:0.25:10;
                    %SDbins=0:1:30;
                    %rlims=[-.2 .2];
                %case 6
                    %tcstage=6;
                    %DVbins=0:0.25:10;
                    %SDbins=0:1:30;
                    %rlims=[-.2 .2];
                %case 1
                    %tcstage=1;
                    %DVbins=0:0.25:10;
                    %SDbins=0:1:30;
                    %rlims=[-.2 .2];

            %end
            FDbins=0:.05:2;
            
            totFDbox=[];
            totFDval=[];
            totFDperc=[];
            percthresh=0.95;
            %for i=subarray
                totFDbox=[totFDbox; QC(i).FDboxvals(:,distdim,stage)];
                totFDval=[totFDval; QC(i).FDboxindex(:,1)];
                totFDperc=[totFDperc; QC(i).FDboxvals_perc(:,distdim,stage)];
            %end
            totFDprop=totFDperc>percthresh;
            totFDordered=sortrows([totFDval totFDbox totFDperc totFDprop]);
            totFDordered(isnan(totFDordered(:,2)),:)=[];
            totFDnum=[1:size(totFDordered,1)]'/size(totFDordered,1);
            totFDordered=[totFDordered totFDnum];
            totFDprocsmooth=smooth(totFDordered(:,4),boxsize);
            totFDpercsmooth=smooth(totFDordered(:,3),boxsize);
            totFDordered=[totFDordered totFDprocsmooth totFDpercsmooth];
            
            
            %clf;
            subplot(3,1,2);
            [a h11 h21]=plotyy(totFDordered(:,1),totFDordered(:,2),totFDordered(:,1),totFDordered(:,5));
            hold(a(1),'on');
            set(h11,'marker','.','linestyle','none','color',[255 0 0]/255,'markersize',1);
            h12=plot(a(1),totFDordered(logical(totFDordered(:,4)),1),totFDordered(logical(totFDordered(:,4)),2),'g.','markersize',1);
            hold(a(1),'off');
            set(a(1),'ylim',rlims,'xlim',[FDbins(1) FDbins(end)],'ycolor',[0 0 0]/255,'YaxisLocation','left','box','off','ytick',rlims);
            set(get(a(1),'ylabel'),'string','FD');
            hline(0,'k');
            axis(a(2));
            set(h21,'marker','.','linestyle','none','color',[0 0 0]/255,'markersize',1);
            set(a(2),'ylim',[0 1],'xlim',[FDbins(1) FDbins(end)],'ycolor',[0 0 0]/255,'xaxislocation','top','xticklabel','');
            hold(a(2),'on');
            h22=plot(a(2),totFDordered(:,1),totFDordered(:,6),'.','color',[0 0 0]/255,'markersize',1);
            h23=plot(a(2),[FDbins(1) FDbins(end)],[0.05 0.05],'k:');
            hold(a(2),'off');
            %title(['Stage ' num2str(stage) ]);
            
            %totDVbox=[];
            %totDVval=[];
            %totDVperc=[];
            %for i=subarray
                %totDVbox=[totDVbox; QC(i).DVboxvals(:,distdim,stage)];
                %totDVval=[totDVval; QC(i).DVboxindex(:,stage)];
                %totDVperc=[totDVperc; QC(i).DVboxvals_perc(:,distdim,stage)];
            %end
%             totDVprop=totDVperc>percthresh;
%             totDVordered=sortrows([totDVval totDVbox totDVperc totDVprop]);
%             totDVordered(isnan(totDVordered(:,2)),:)=[];
%             totDVnum=[1:size(totDVordered,1)]'/size(totDVordered,1);
%             totDVordered=[totDVordered totDVnum];
%             totDVprocsmooth=smooth(totDVordered(:,4),boxsize);
%             totDVpercsmooth=smooth(totDVordered(:,3),boxsize);
%             totDVordered=[totDVordered totDVprocsmooth totDVpercsmooth];
%             
%             
%             subplot(3,1,2);
%             [a h11 h21]=plotyy(totDVordered(:,1),totDVordered(:,2),totDVordered(:,1),totDVordered(:,5));
%             hold(a(1),'on');
%             set(h11,'marker','.','linestyle','none','color',[255 0 0]/255,'markersize',1);
%             h12=plot(a(1),totDVordered(logical(totDVordered(:,4)),1),totDVordered(logical(totDVordered(:,4)),2),'g.','markersize',1);
%             hold(a(1),'off');
%             set(a(1),'ylim',rlims,'xlim',[DVbins(1) DVbins(end)],'ycolor',[0 0 0]/255,'YaxisLocation','left','box','off','ytick',rlims);
%             set(get(a(1),'ylabel'),'string','DV');
%             hline(0,'k');
%             axis(a(2));
%             set(h21,'marker','.','linestyle','none','color',[0 0 0]/255,'markersize',1);
%             set(a(2),'ylim',[0 1],'xlim',[DVbins(1) DVbins(end)],'ycolor',[0 0 0]/255,'xaxislocation','top','xticklabel','');
%             hold(a(2),'on');
%             h22=plot(a(2),totDVordered(:,1),totDVordered(:,6),'.','color',[0 0 0]/255,'markersize',1);
%             h23=plot(a(2),[DVbins(1) DVbins(end)],[0.05 0.05],'k:');
%             hold(a(2),'off');
%             
%             
%             totSDbox=[];
%             totSDval=[];
%             totSDperc=[];
%             for i=subarray
%                 totSDbox=[totSDbox; QC(i).SDboxvals(:,distdim,stage)];
%                 totSDval=[totSDval; QC(i).SDboxindex(:,stage)];
%                 totSDperc=[totSDperc; QC(i).SDboxvals_perc(:,distdim,stage)];
%             end
%             totSDprop=totSDperc>percthresh;
%             totSDordered=sortrows([totSDval totSDbox totSDperc totSDprop]);
%             totSDordered(isnan(totSDordered(:,2)),:)=[];
%             totSDnum=[1:size(totSDordered,1)]'/size(totSDordered,1);
%             totSDordered=[totSDordered totSDnum];
%             totSDprocsmooth=smooth(totSDordered(:,4),boxsize);
%             totSDpercsmooth=smooth(totSDordered(:,3),boxsize);
%             totSDordered=[totSDordered totSDprocsmooth totSDpercsmooth];
%             
%             
%             subplot(3,1,3);
%             [a h11 h21]=plotyy(totSDordered(:,1),totSDordered(:,2),totSDordered(:,1),totSDordered(:,5));
%             hold(a(1),'on');
%             set(h11,'marker','.','linestyle','none','color',[255 0 0]/255,'markersize',1);
%             h12=plot(a(1),totSDordered(logical(totSDordered(:,4)),1),totSDordered(logical(totSDordered(:,4)),2),'g.','markersize',1);
%             hold(a(1),'off');
%             set(a(1),'ylim',rlims,'xlim',[SDbins(1) SDbins(end)],'ycolor',[0 0 0]/255,'YaxisLocation','left','box','off','ytick',rlims);
%             set(get(a(1),'ylabel'),'string','SD');
%             hline(0,'k');
%             axis(a(2));
%             set(h21,'marker','.','linestyle','none','color',[0 0 0]/255,'markersize',1);
%             set(a(2),'ylim',[0 1],'xlim',[SDbins(1) SDbins(end)],'ycolor',[0 0 0]/255,'xaxislocation','top','xticklabel','');
%             hold(a(2),'on');
%             h22=plot(a(2),totSDordered(:,1),totSDordered(:,6),'.','color',[0 0 0]/255,'markersize',1);
%             h23=plot(a(2),[SDbins(1) SDbins(end)],[0.05 0.05],'k:');
%             hold(a(2),'off');
            
            %saveas(gcf,['PANELS/RANDEXPPLOT_stage' num2str(stage) '.tiff'],'tiff');
            
            
            
            %clf;
            subplot(3,1,3);
            [a h11 h21]=plotyy(totFDordered(:,1),totFDordered(:,3),totFDordered(:,1),totFDordered(:,5));
            hold(a(1),'on');
            set(h11,'marker','.','linestyle','none','color',[255 0 0]/255,'markersize',1);
            h12=plot(a(1),totFDordered(logical(totFDordered(:,4)),1),totFDordered(logical(totFDordered(:,4)),3),'g.','markersize',1);
            hold(a(1),'off');
            set(a(1),'ylim',[0 1],'xlim',[FDbins(1) FDbins(end)],'ycolor',[255 0 0]/255,'YaxisLocation','left','box','off','ytick',[0 1]);
            set(get(a(1),'ylabel'),'string','FD');
            hline(0.5,'k');
            axis(a(2));
            set(h21,'marker','.','linestyle','none','color',[0 0 0]/255,'markersize',1);
            set(a(2),'ylim',[0 1],'xlim',[FDbins(1) FDbins(end)],'ycolor',[0 0 0]/255,'xaxislocation','top','xticklabel','');
            hold(a(2),'on');
            h22=plot(a(2),totFDordered(:,1),totFDordered(:,7),'.','color',[0 0 0]/255,'markersize',1);
            hold(a(2),'off');
            %title(['Stage ' num2str(stage) ]);
            
%             subplot(3,1,2);
%             [a h11 h21]=plotyy(totDVordered(:,1),totDVordered(:,3),totDVordered(:,1),totDVordered(:,5));
%             hold(a(1),'on');
%             set(h11,'marker','.','linestyle','none','color',[255 0 0]/255,'markersize',1);
%             h12=plot(a(1),totDVordered(logical(totDVordered(:,4)),1),totDVordered(logical(totDVordered(:,4)),3),'g.','markersize',1);
%             hold(a(1),'off');
%             set(a(1),'ylim',[0 1],'xlim',[DVbins(1) DVbins(end)],'ycolor',[255 0 0]/255,'YaxisLocation','left','box','off','ytick',[0 1]);
%             set(get(a(1),'ylabel'),'string','DV');
%             hline(0.5,'k');
%             axis(a(2));
%             set(h21,'marker','.','linestyle','none','color',[0 0 0]/255,'markersize',1);
%             set(a(2),'ylim',[0 1],'xlim',[DVbins(1) DVbins(end)],'ycolor',[0 0 0]/255,'xaxislocation','top','xticklabel','');
%             hold(a(2),'on');
%             h22=plot(a(2),totDVordered(:,1),totDVordered(:,7),'.','color',[0 0 0]/255,'markersize',1);
%             hold(a(2),'off');
%             
%             subplot(3,1,3);
%             [a h11 h21]=plotyy(totSDordered(:,1),totSDordered(:,3),totSDordered(:,1),totSDordered(:,5));
%             hold(a(1),'on');
%             set(h11,'marker','.','linestyle','none','color',[255 0 0]/255,'markersize',1);
%             h12=plot(a(1),totSDordered(logical(totSDordered(:,4)),1),totSDordered(logical(totSDordered(:,4)),3),'g.','markersize',1);
%             hold(a(1),'off');
%             set(a(1),'ylim',[0 1],'xlim',[SDbins(1) SDbins(end)],'ycolor',[255 0 0]/255,'YaxisLocation','left','box','off','ytick',[0 1]);
%             set(get(a(1),'ylabel'),'string','SD');
%             hline(0.5,'k');
%             axis(a(2));
%             set(h21,'marker','.','linestyle','none','color',[0 0 0]/255,'markersize',1);
%             set(a(2),'ylim',[0 1],'xlim',[SDbins(1) SDbins(end)],'ycolor',[0 0 0]/255,'xaxislocation','top','xticklabel','');
%             hold(a(2),'on');
%             h22=plot(a(2),totSDordered(:,1),totSDordered(:,7),'.','color',[0 0 0]/255,'markersize',1);
%             hold(a(2),'off');
%             
%             %saveas(gcf,['PANELS/RANDEXPPLOT_stage' num2str(stage) '_p.tiff'],'tiff');
        %end
        
savefig([dtseriesName '_PowerPlot4'],gcf,'-r300','png','-rgb');  


end

