function [func_blobs,func_blob_cores,func_blob_borders,func_blob_points]=fcAreas_peak2dfp(inputMatrix,peak_sigma,area_sigma,maxInd,minPeakZ,minDist,maskMatrix,maskPercentage,maskValue,maxRadius,extras,visuals)
% Takes an etaEdges map (made by Alex's fc_areas routines) and turns it into a potential area map
%
% inputs are the input_matrix, mask, settings...
% 3/30/09 1.0 initial

%%

[a,b]=size(inputMatrix);
min_blob_size=5;

% smooth alot to find the real peaks
	if peak_sigma ~=0
		GaussianDieOff = .0001;  % level to which the gaussian should drop, basically zero
		pw = 1:30; % possible widths
		ssq = peak_sigma^2;
		width = find(exp(-(pw.*pw)/(2*ssq))>GaussianDieOff,1,'last');
		if isempty(width)
			width = 1;  % the user entered a really small peak_sigma
		end
		t = (-width:width);
		H=fspecial('gaussian',length(t),peak_sigma); % make the gaussian
		smoothedInputMatrix=imfilter(inputMatrix,H,'replicate');
	else
		smoothedInputMatrix=inputMatrix;
	end

% find the extrema
    [zmax,imax,zmin,imin]=extrema2(smoothedInputMatrix);
    [xmax,ymax]=ind2sub([a b],imax);
    zmax=inputMatrix(imax);

% Apply numerical thresholds for peak strength (minPeakZ) and number (maxInd)
    topind=sum(zmax>minPeakZ);
    if topind>maxInd
    	topind=maxInd;
    end
    
% smooth slightly to reduce noise 
	if area_sigma ~=0
		GaussianDieOff = .0001;  % level to which the gaussian should drop, basically zero
		pw = 1:30; % possible widths
		ssq = area_sigma^2;
		width = find(exp(-(pw.*pw)/(2*ssq))>GaussianDieOff,1,'last');
		if isempty(width)
			width = 1;  % the user entered a really small area_sigma
		end
		t = (-width:width);
		H=fspecial('gaussian',length(t),area_sigma); % make the gaussian
		inputMatrix=imfilter(inputMatrix,H,'replicate');
	end

    
% First pass: consolidate peaks closer than minDist
	otherspots=zeros(a,b);
	count=1;
	clear xlist; clear ylist; clear zlist;
	peaklist=0;
	disp('consolidating peaks')
	for i=1:topind
    	this_spot=zeros(a,b);this_spot(xmax(i),ymax(i))=1; % binary map of current spot
    	if sum(sum(this_spot.*maskMatrix))~=0 % point must be on brain...
			distmap=bwdist(this_spot);distmask=distmap<minDist; % mask - distance from peak
			if sum(distmask.*otherspots)==0 % distance between peaks
	    		xlist(count,1)=xmax(i);
	    		ylist(count,1)=ymax(i);
	    		zlist(count,1)=zmax(i);
	    		peaklist(count,1)=i;
				otherspots=this_spot+otherspots;
	%    		disp(['1st pass: peak ' num2str(i) ' continues as blob ' num2str(count)])
	    		count=count+1;
	    	end
	    end
    end
    if sum(peaklist)==0
		disp(['no peaks survived the first pass based on peak_sigma:' num2str(peak_sigma) ' max#:' num2str(maxInd) ' minPeakZ:' num2str(minPeakZ) ' minDist:' num2str(minDist)])
		return
	else
		disp([num2str(count-1) ' peaks survived the first pass based on peak_sigma:' num2str(peak_sigma) ' max#:' num2str(maxInd) ' minPeakZ:' num2str(minPeakZ) ' minDist:' num2str(minDist)])
	end
    
% Second pass: grow the peaks into blobs:
    listcount=size(peaklist,1);
    func_blobs=zeros(a,b);
    clear bloblist;
	otherspots=zeros(a,b);
    xbloblist=0;
    ybloblist=0;
    count=1;
    cutoffmask=(inputMatrix.*maskMatrix)>maskValue; % mask - blobs must have values greater than this
	disp('growing blobs')
	for i=1:listcount
		others_distmap=bwdist(otherspots);
		this_spot=zeros(a,b);this_spot(xlist(i),ylist(i))=1; % binary map of current spot
		if sum(this_spot.*(func_blobs))==0 % this spot can't be inside other blob, THIS IS THE BIG DIFFERENCE IN THE PASSES and is distinct from peak_4dfp
			distmap=bwdist(this_spot);distmask=distmap<maxRadius; % mask - distance from peak
			closer_to_this_point=distmap<others_distmap;
		  	dropoffmask=inputMatrix>maskPercentage*zlist(i); % mask - relative to peak strength
		  	
			this_blob=bwselect(closer_to_this_point.*dropoffmask.*distmask.*cutoffmask,ylist(i),xlist(i),4); % be connected to peak too
	%		this_blob=bwmorph(this_blob,'diag'); % fill corner pieces, then
		%	this_blob=bwfill(this_blob,'holes',8); % fill the holes in the blob
	    	if size(find(this_blob),1)>=min_blob_size % size thresholding
	    		func_blobs(find(this_blob))=count;
	    	   	xbloblist(count,1)=xlist(i);
    			ybloblist(count,1)=ylist(i);
    			bloblist(count,1)=count;
	    		count=count+1;
%	    		disp(['2nd pass: blob ' num2str(i) ' survived'])
   				otherspots=this_spot+otherspots;
	    	else
	    		disp(['point ' num2str(i) ' was too small'])
	    	end
	    else
	    	disp(['point ' num2str(i) ' was inside a previous blob'])
		end
	end
	
	% trim out isolated pieces of each blob
  	disp('trimming islands of blobs')
   	for i=1:size(bloblist,1)
   		this_blob2=(func_blobs==bloblist(i));
   		this_blob_trimmed=bwselect(this_blob2,ybloblist(i),xbloblist(i),4);
   		func_blobs=func_blobs.*~(this_blob2.*~this_blob_trimmed);
%	 		disp(['making cores for blob: ' num2str(i)])
   	end
	
	if sum(xbloblist)==0
		disp(['no blobs survived the second pass based on %>' num2str(maskPercentage) ' value>' num2str(maskValue) ' maxRadius<' num2str(maxRadius)])
		if visuals==1
			area_colormap=[0 0 0;rand(listcount-1,3)];
		    showme(smoothedInputMatrix);
		    hold on
		    plot(ymax,xmax,'w.')
		    hold off
		    title(['smoothed map (gaussian peak_sigma is ' num2str(peak_sigma) ') with peaks'])
		end
		func_blob_borders=zeros(a,b,'single');
		func_blob_points=zeros(1,2);
		return
	else
		disp([num2str(count-1) ' blobs survived the second pass based on %>' num2str(maskPercentage) ' value>' num2str(maskValue) ' maxRadius<' num2str(maxRadius)])		
		func_blob_points=[xbloblist ybloblist];
	end

if extras==1	
	% split borders and cores of regions, will upgrade to tracing borders later
		func_blob_borders=zeros(a,b,'single');
		func_blob_BORDERS=bwperim(func_blobs,8);
	%	offset=size(func_blobs,1);
   		disp('getting borders for blobs')
	   	for i=1:size(bloblist,1)
	   		this_blob2=(func_blobs==bloblist(i));
	   		this_blob_border=bwperim(this_blob2,8);
	   		%starting_point=find(this_blob_border,1);
	   		%	for j=[1 -offset+1 -offset -offset-1 -1 offset-1 offset offset+1]
	   		%		if this_blob_border(current_point+j)
	   		%			perimeter(count)=current_point+j;
	   		%			count=count+1;
	   		%			current_point=current_point+j;
	   		%		end
	   		func_blob_borders=func_blob_borders+(i*this_blob_border);
%	   		disp(['getting borders for blob: ' num2str(i)])
	   	end
	   	func_blob_cores=func_blobs;
	%	trim_index=~func_blob_BORDERS.*(func_blob_borders~=0);
	   	trim_index=func_blob_borders~=0;
	   	func_blob_cores(find(trim_index))=0;
else
	func_blob_borders=func_blobs;
	func_blob_cores=func_blobs;
end
   	disp(['coverage is ' num2str(sum(find(func_blobs))/sum(find(maskMatrix))) ' of all surface'])
   	disp(['coverage is ' num2str(sum(find(func_blobs))/sum(find(maskMatrix.*(inputMatrix>max([maskValue; minPeakZ*maskPercentage]))))) ' of above ' num2str(max([maskValue; minPeakZ*maskPercentage]))])
   	
% put on a show?
if visuals==1
	figure
	colormap(jet(256))
	area_colormap=[0 0 0;rand(listcount-1,3)];
	subaxis(1,3,1,'S',.005,'M',.005)
    imagesc(smoothedInputMatrix);axis image; axis xy;axis off;
    hold on
%    plot(ybloblist,xbloblist,'ws')
    plot(ylist,xlist,'w.')
    hold off
    title(['smoothed gradient (gaussian peaksigma:' num2str(peak_sigma) ') with ' num2str(topind) ' peaks >=' num2str(zmax(topind))])
    subaxis(1,3,2,'S',.005,'M',.005)
    imagesc(inputMatrix);axis image; axis xy;axis off;
    hold on
    plot(ybloblist,xbloblist,'ws')
    plot(ylist,xlist,'w.')
    hold off
    title(['for areas (gaussian areasigma:' num2str(area_sigma) ') with ' num2str(topind) ' peaks >=' num2str(zmax(topind))])
    subaxis(1,3,3,'S',.005,'M',.005)
    underImage=real2rgb(inputMatrix,'-gray');
	overlay_colormap=[0 0 0;rand(max(max(func_blobs)),3)];
	overImage=real2rgb(func_blobs,overlay_colormap);
	totalImage=overImage;
	totalImage(overImage==0)=underImage(overImage==0);
    imagesc(totalImage);axis image; axis xy;axis off;
    title(['area segmentation'])
    hold on;
    plot(ybloblist,xbloblist,'w.')
    hold off;
    title(['There are: ' num2str(count-1) ' areas left, minPeakZ>' num2str(minPeakZ) ' dist>' num2str(minDist) ' %>' num2str(maskPercentage) ' value>' num2str(maskValue) ' maxRadius<' num2str(maxRadius)])
%    showme(func_blob_borders);colormap(area_colormap);
%    hold on;
%    for i=1:count-1
%    	text(ybloblist(i),xbloblist(i),num2str(bloblist(i)),'HorizontalAlignment','center','Color','white');
%    end
%    hold off;
end
	    
    

    
    