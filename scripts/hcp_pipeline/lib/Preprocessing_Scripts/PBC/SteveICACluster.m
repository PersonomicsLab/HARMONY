function [dpRSN] = SteveICACluster(ts,tr)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

%ts is your TIMExNODES data matrix
%DD is a vector of values from 1 to NODES saying which nodes are worth keeping (start with DD=1:N)
%tr is…….have a guess (in seconds)
%icov is regularised inverse covariance - for now you can just use the inverse of net0


%change the system call to point to your group-ICA maps

ts = load(ts);

N=size(ts,2);  DD=1:N;  T=size(ts,1);  %TT=T/Nsub;

net0=corrcoef(ts);  net0(eye(N)>0)=0;  rstd0=1/sqrt(T/(4/tr));       znet0=0.5*log((1+net0)./(1-net0))/rstd0;  znet0(eye(N)>0)=0;
%net1=icov(ts,0);    net1(eye(N)>0)=0;  rstd1=1/sqrt((T-N)/(4/tr));   znet1=0.5*log((1+net1)./(1-net1))/rstd1;  znet1(eye(N)>0)=0;
%net2=icov(ts,10);   net2(eye(N)>0)=0;                                znet2=0.5*log((1+net2)./(1-net2))/rstd1;  znet2(eye(N)>0)=0;
net1=inv(net0);    net1(eye(N)>0)=0;  rstd1=1/sqrt((T-N)/(4/tr));   znet1=0.5*log((1+net1)./(1-net1))/rstd1;  znet1(eye(N)>0)=0;
net2=inv(net0);   net2(eye(N)>0)=0;                                znet2=0.5*log((1+net2)./(1-net2))/rstd1;  znet2(eye(N)>0)=0;


grot=ts(:,DD); xx=ts(:,setdiff(1:size(ts,2),DD)); grot=grot-xx*(pinv(xx)*grot); grot=corrcoef(grot);
  usenet=0.5*log((1+grot)./(1-grot))/rstd0; usenet(eye(length(usenet))>0)=0; usenet(usenet<0)=0;
figure(101);  clear y;  N=length(DD);  gap=.5/(N+1);  grot=2*max(abs(usenet(:)));
for J = 1:N, for I = 1:J-1,   y((I-1)*(N-I/2)+J-I) = 0.5 - usenet(I,J)/grot;  end; end;
  yyRSN=linkage(y,'ward');
subplot('position',[0 0.8 1 0.2]);
  [dh,dt,dpRSN]=dendrogram(yyRSN,0,'colorthreshold',.75);  set(dh,'LineWidth',3); set(gca,'ytick',[]);
  two = 1 + 1;
%subplot('position',[gap 0 1-2*gap 0.59]); i=DD(dpRSN);
%  grot=tril(znet0(i,i))/30 + triu(znet2(i,i))/15; grot=max(min(grot,0.95),-0.95);  grot(eye(length(grot))>0)=Inf;
%  grotc=colormap;  grotc(end,:)=[.8 .8 .8];  colormap(grotc);  imagesc(grot,[-1 1]); axis off;
%system(sprintf('slices_summary %s.ica/melodic_IC 3 /usr/local/fsl/data/standard/MNI152_T1_2mm_brain grot.png %s',BASE,num2str(DD(dpRSN)-1)));
  %grot=imread('grot.png');  subplot('position',[gap 0.6 1-2*gap 0.165]); imagesc(grot); axis off;
%set(gcf,'PaperPositionMode','auto','Position',[10 10 4000 1500]); %print('-dpng',sprintf('%s/hier-full-ward.png',DIR));


end

