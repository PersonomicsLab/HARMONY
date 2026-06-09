%icaDim.m
%   Find optimal dimensionality of ICA decomposition using variance normalization  
%   and adjusting the eigen spectrum according to an estimated null eigenspectrum 
%   and finding the maximum value in resulting laplacian
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Inputs:
%   Origdata - Dense Timeseries Array
%Outputs:
%   Out.dim - optimal dimensionality estimated by maximum of resulting laplacian
%   Out.lambdaAdj - eigenvalues adjusted by dividing estimated null spectrum
%   Out.EN - estimated null eigenspectrum
%   Out.x - optimal input parameter for EN calculation via Feta()
%   Out.dataOut - data adjusted for null eigenspectrum
%   Out.NewDOF - New DOF of adjusted data
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Created:
%CJD - 2017/01/20
%Modified:
%XXX - XXXX/XX/XX : Modifications*


function [Out] = icaDimOrig(Origdata,DEMDT,VN,Iterate)

%%%%%%%%%%%%%%%%%%%%
%Variables
step = 0.001; %Range step for input to Feta()
Out.VNDIM=VN; %Variance Normalization Dimensionality initially set to 1
lnb = 0.4; %Lower noise bound for Golden Section Search
stabThresh = Iterate; %How many iterations meeting dimThresh criterion (1 for VNDIM=1 results, 2 for converged results)
EigDn=[0:0.05:0.95;0.05:0.05:1.00];
%EigDn=[0:0.05:0.90;0.1:0.05:1.00];
%EigDn=[0:0.05:0.80;0.2:0.05:1.00];

%%%%%%%%%%%%%%%%%%%%

%Remove Constant Timeseries and Detrend Data
if DEMDT==1
    data = Origdata(std(Origdata,[],2)>0,:);
    data_detrend = detrend(data')';
    data_trend = data - data_detrend;
else
    data = Origdata(std(Origdata,[],2)>0,:);
    data_detrend = demean(data')';
    data_trend = single(zeros(size(data,1),size(data,2)));
end

%Precompute PCA reconstruction
[u,EigS,v]=nets_svds(data_detrend',0); %Eigenvalues of detrended data
Out.DOF=sum(diag(EigS)>(std(diag(EigS))*0.1)); %Compute degrees of freedom

c=1;
stabCount = 0;
while stabCount < stabThresh %Loop until dim output is stable
        
    c
    
    %Variance normalization via PCA reconstruction: Isolate unstructured noise
    if VN~=0
      noise_unst = (u(:,Out.VNDIM(c):Out.DOF)*EigS(Out.VNDIM(c):Out.DOF,Out.VNDIM(c):Out.DOF)*v(:,Out.VNDIM(c):Out.DOF)')';
      Out.noise_unst_std = max(std(noise_unst,[],2),0.001);
      data_detrend_vn = data_detrend ./ repmat(Out.noise_unst_std,1,size(data_detrend,2));
    elseif VN==0
      data_detrend_vn = data_detrend;
      Out.noise_unst_std = single(ones(size(data_detrend,1),1));
    end
    if size(data_detrend_vn,1)<size(data_detrend_vn,2)
        [~, d_pcaNorm]=eig(cov(data_detrend_vn'));
    else
        [~, d_pcaNorm]=eig(cov(data_detrend_vn));
    end
    Out.lambda_pcaNorm=flipud(diag(d_pcaNorm));
        
    %Golden Section Search based on pointwise distance from estimated fxn &
    %data
    %EigDn1=round(Out.DOF*lnb); %Isolate search to noise
    %EigDn2=round(Out.DOF-1);
%     for i=1:length(EigDn)
%         i
%       EigDn1=(floor(Out.DOF*EigDn(1,i))+1);
%       EigDn2=(ceil(Out.DOF*EigDn(2,i)));
%       a = 1; %Lower bound for search range
%       b = length(data_detrend_vn); %Upper bound for search range
%       epsilon = 0.0000001; %Accuracy/stopping criterion
%       iter = 500; %# iterations/secondary stopping criterion
%       tau = double((sqrt(5)-1)/2); %Golden ratio (constant), 0.618...
%       k = 0; %Iteration count
%       
%       %Initial section ranges to instantiate optimization
%       x1 = a+(1-tau)*(b-a);
%       x2 = a+tau*(b-a);
%       
%       %Calculate initial null spectra
%       EN_x1 = iFeta([0:step:5],Out.DOF,x1)'; %Call feta to calc null spectrum
%       %EN_x1=EN_x1+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x1); %Remove offset between null & data
%       EN_x1=EN_x1*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x1(EigDn1:EigDn2)); %Remove offset between null & data
%       f_x1 = lpdist([EN_x1(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']); %Compute pairwise distance b/w null & data
%       
%       EN_x2 = iFeta([0:step:5],Out.DOF,x2)';
%       %EN_x2=EN_x2+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x2);
%       EN_x2=EN_x2*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x2(EigDn1:EigDn2));
%       f_x2 = lpdist([EN_x2(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
%       
%       while (abs(b-a)>epsilon) || (k<iter) %Loop until low error OR max iter met
%           k=k+1;
%           %Check both terms for minimal pairwise distance and continue toward minimum
%           if (f_x1<f_x2)
%               b=x2;
%               x2=x1;
%               f_x2=f_x1;%don't recompute, this is the entire point of golden search
%               EN_x2=EN_x1;
%               x1=a+(1-tau)*(b-a);
%               
%               EN_x1 = iFeta([0:step:5],Out.DOF,x1)';
%               %EN_x1=EN_x1+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x1);
%               EN_x1=EN_x1*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x1(EigDn1:EigDn2));
%               f_x1 = lpdist([EN_x1(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
%               
%               %EN_x2 = iFeta([0:step:5],Out.DOF,x2)';
%               %%EN_x2=EN_x2+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x2);
%               %EN_x2=EN_x2*median(Out.lambda_pcaNorm(1:Out.DOF)./EN_x2);
%               %f_x2 = lpdist([EN_x2(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
%           else
%               a=x1;
%               x1=x2;
%               f_x1=f_x2;
%               EN_x1=EN_x2;
%               x2=a+tau*(b-a);
%               
%               %EN_x1 = iFeta([0:step:5],Out.DOF,x1)';
%               %%EN_x1=EN_x1+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x1);
%               %EN_x1=EN_x1*median(Out.lambda_pcaNorm(1:Out.DOF)./EN_x1);
%               %f_x1 = lpdist([EN_x1(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
%               
%               EN_x2 = iFeta([0:step:5],Out.DOF,x2)';
%               %EN_x2=EN_x2+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x2);
%               EN_x2=EN_x2*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x2(EigDn1:EigDn2));
%               f_x2 = lpdist([EN_x2(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
%           end
%           k = k+1;
%       end
%       
%       %Compute null spectrum w/ optimal pairwise distance for output
%       if (f_x1<f_x2)
%           EN_x = iFeta([0:step:5],Out.DOF,x1)';
%           x(i) = x1;
%       else
%           EN_x = iFeta([0:step:5],Out.DOF,x2)';
%           x(i) = x2;
%       end
%       
%       EN(:,i) = EN_x*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x(EigDn1:EigDn2));
%       f(i) = lpdist([EN(:,i)'; Out.lambda_pcaNorm(1:Out.DOF)']);
%     end
% 
%     [Out.x(c) I] = max(x);
%     Out.EN = EN(:,I);
%     Range=[ones(1,I) zeros(1,length(x)-I)];
%     Close=x>(Out.x(c)-(Out.x(c)*0.05));
%     Range=(Range+Close)>0;
%     Range=find(Range==1,1,'last');
%     Range=(ceil(Out.DOF*EigDn(2,Range)));
         

    EigDn1=round(Out.DOF*lnb); %Isolate search to noise
    EigDn2=round(Out.DOF-1);
    
    a = 1; %Lower bound for search range
    b = length(data_detrend_vn); %Upper bound for search range
    epsilon = 0.0000001; %Accuracy/stopping criterion
    iter = 500; %# iterations/secondary stopping criterion
    tau = double((sqrt(5)-1)/2); %Golden ratio (constant), 0.618...
    k = 0; %Iteration count
    
    %Initial section ranges to instantiate optimization
    x1 = a+(1-tau)*(b-a);
    x2 = a+tau*(b-a);
    
    %Calculate initial null spectra
    EN_x1 = iFeta([0:step:5],Out.DOF,x1)'; %Call feta to calc null spectrum
    %EN_x1=EN_x1+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x1); %Remove offset between null & data
    EN_x1=EN_x1*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x1(EigDn1:EigDn2)); %Remove offset between null & data
    f_x1 = lpdist([EN_x1(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']); %Compute pairwise distance b/w null & data
  
    EN_x2 = iFeta([0:step:5],Out.DOF,x2)';
    %EN_x2=EN_x2+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x2);
    EN_x2=EN_x2*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x2(EigDn1:EigDn2));
    f_x2 = lpdist([EN_x2(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
    
    while (abs(b-a)>epsilon) || (k<iter) %Loop until low error OR max iter met
        k=k+1;
        %Check both terms for minimal pairwise distance and continue toward minimum
        if (f_x1<f_x2)
            b=x2;
            x2=x1;
            f_x2=f_x1;%don't recompute, this is the entire point of golden search
            EN_x2=EN_x1;
            x1=a+(1-tau)*(b-a);
            
            EN_x1 = iFeta([0:step:5],Out.DOF,x1)';
            %EN_x1=EN_x1+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x1);
            EN_x1=EN_x1*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x1(EigDn1:EigDn2));
            f_x1 = lpdist([EN_x1(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
            
            %EN_x2 = iFeta([0:step:5],Out.DOF,x2)';
            %%EN_x2=EN_x2+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x2);
            %EN_x2=EN_x2*median(Out.lambda_pcaNorm(1:Out.DOF)./EN_x2);
            %f_x2 = lpdist([EN_x2(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
        else
            a=x1;
            x1=x2;
            f_x1=f_x2;
            EN_x1=EN_x2;
            x2=a+tau*(b-a);
            
            %EN_x1 = iFeta([0:step:5],Out.DOF,x1)';
            %%EN_x1=EN_x1+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x1);
            %EN_x1=EN_x1*median(Out.lambda_pcaNorm(1:Out.DOF)./EN_x1);
            %f_x1 = lpdist([EN_x1(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
            
            EN_x2 = iFeta([0:step:5],Out.DOF,x2)';
            %EN_x2=EN_x2+median(Out.lambda_pcaNorm(1:Out.DOF)-EN_x2);
            EN_x2=EN_x2*median(Out.lambda_pcaNorm(EigDn1:EigDn2)./EN_x2(EigDn1:EigDn2));
            f_x2 = lpdist([EN_x2(EigDn1:EigDn2)'; Out.lambda_pcaNorm(EigDn1:EigDn2)']);
        end
        k = k+1;
    end
    
    %Compute null spectrum w/ optimal pairwise distance for output
    if (f_x1<f_x2)
        Out.EN = iFeta([0:step:5],Out.DOF,x1)';
        Out.x(c) = x1;
    else
        Out.EN = iFeta([0:step:5],Out.DOF,x2)';
        Out.x(c) = x2;
    end
    
    %Remove offset from null spectrum
    Out.EN = Out.EN*median(Out.lambda_pcaNorm(EigDn1:EigDn2) ./ Out.EN(EigDn1:EigDn2));
    
    %Divide eigenvalues by null for adjusted output values
    Out.lambdaAdj = abs(Out.lambda_pcaNorm(1:Out.DOF)./(Out.EN));
    
    %Normalize adjusted eigenvalues to 1 for input to laplacian
    Out.lambdaAdj_norm = Out.lambdaAdj ./ max(Out.lambdaAdj);
    Out.pcaDim_lambdaAdj = pca_dim(Out.lambdaAdj_norm(1:Out.DOF)',Out.x(c));
    
    %Maximum of laplacian is estimate of optimal dimensionality
    [~, Out.calcDim]=max(Out.pcaDim_lambdaAdj.lap(1:length(Out.pcaDim_lambdaAdj.lap)));
    
    if VN~=1
      stabCount = 2;
    end
    
    %Next loop will use calculated dimensionality
    c=c+1;

    Out.VNDIM(c) = Out.calcDim   

    %Store dims in array, check number of occurances to prevent dim loops
    stabCount = sum(Out.VNDIM==Out.calcDim);
    
end %End while loop for dim calcs

[u,EigS,v]=nets_svds(demean(data_detrend_vn)',0);
u(isnan(u))=0; v(isnan(v))=0;
Out.EigSAdj=single(zeros(length(EigS),1));
Out.grot_one=diag(EigS(1:length(Out.EN),1:length(Out.EN)));
Out.grot_two=Out.grot_one.^2;
Out.grot_three=(Out.grot_two./max(Out.grot_two)).*max(Out.lambda_pcaNorm);
Out.grot_four=Out.grot_three-(Out.EN/median((Out.lambda_pcaNorm(1:Out.DOF)./max(Out.lambda_pcaNorm(1:Out.DOF)))./(diag(EigS(1:Out.DOF,1:Out.DOF).^2)./max(diag(EigS(1:Out.DOF,1:Out.DOF).^2)))));
Out.grot_five=(Out.grot_four./max(Out.lambda_pcaNorm)).*max(diag(EigS.^2));
firstOne = min(find(Out.grot_five <= 0));
Out.grot_six=Out.grot_five;
if ~length(firstOne)==0
    Out.grot_six(firstOne:end) = 0;
    Out.NewDOF=firstOne-1
else
    Out.NewDOF=length(Out.grot_six)
end
Out.EigSAdj(1:length(Out.EN))=sqrt(Out.grot_six);

Out.data=single(zeros(size(Origdata,1),size(Origdata,2)));
Out.data(std(Origdata,[],2)>0,:)=data_trend + (((u*diag(Out.EigSAdj)*v')'+repmat(mean(data_detrend_vn),size(data_detrend_vn,1),1)) .* repmat(Out.noise_unst_std,1,size(data_detrend_vn,2)));

temp=single(zeros(size(Origdata,1),1)); temp(std(Origdata,[],2)>0,:)=Out.noise_unst_std; Out.noise_unst_std=max(temp,0.001); clear temp;

end %End function

function [out] = lpdist(in)
    out=pdist(log(in));
end

