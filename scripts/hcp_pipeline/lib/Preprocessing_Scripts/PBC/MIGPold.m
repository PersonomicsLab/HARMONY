function [ output_args ] = MIGP(txtfile,wbcommand,dPCAint,dPCA,outputPCA,VN)
%This code runs MIGP on a single subject and expects to find these
%functions on the path:
%ciftiopen.m
%ciftisave.m
%demean.m
%ss_svds.m
fid = fopen(txtfile);
txtfileArray = textscan(fid,'%s');

txtfileArray = txtfileArray{1,1};

I=randperm(length(txtfileArray));
for i=1:length(txtfileArray)
    R=I(i);
    dtseriesName = txtfileArray{R,1}
    dtseries = ciftiopen([dtseriesName '.dtseries.nii'],wbcommand);
    if strcmp(VN,'YES')        
        vn = ciftiopen([dtseriesName '_vn.dscalar.nii'],wbcommand);
        bias = ciftiopen([dtseriesName '_bias.dscalar.nii'],wbcommand);
    end
    %Steve Smith Group PCA
    grot=demean(dtseries.cdata')'; clear dtseries.cdata;
    if i == 1
        %grot=grot';
        %[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  % var-norm
        %grot=grot';
        if strcmp(VN,'YES')        
            grot=grot.*repmat(bias.cdata,1,size(grot,2));
            grot=grot./repmat(max(vn.cdata,0.001),1,size(grot,2));
        end    
        %grot=grot./repmat(max(std(grot,[],2),0.001),1,size(grot,2));
        W=demean(double(grot)'); clear grot;
        Ntime=size(W,1);
    elseif i > 1
        %grot=grot';
        %[uu,ss,vv]=ss_svds(grot,30); vv(abs(vv)<2.3*std(vv(:)))=0; stddevs=max(std(grot-uu*ss*vv'),0.001); grot=grot./repmat(stddevs,size(grot,1),1);  % var-norm
        %grot=grot';
        if strcmp(VN,'YES')        
            grot=grot.*repmat(bias.cdata,1,size(grot,2));
            grot=grot./repmat(max(vn.cdata,0.001),1,size(grot,2));
        end    
        %grot=grot./repmat(max(std(grot,[],2),0.001),1,size(grot,2));
        W=[W; demean(double(grot)')]; clear grot;
        [uu,dd]=eigs(W*W',min(dPCAint,size(W,1)-1));  W=uu'*W; clear uu dd; % reduce W to dPCAint eigenvectors                                % reduce working space (comment out for modeG)
    end    

end

BO = dtseries;
BO.cdata=single(W(1:min(dPCA,size(W,1)-1),:)');
%End Steve Smith Group PCA

ciftisave(BO,outputPCA,wbcommand);

end

