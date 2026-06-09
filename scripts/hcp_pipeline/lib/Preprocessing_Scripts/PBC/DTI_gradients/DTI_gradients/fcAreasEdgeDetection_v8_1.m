function Edges=fcAreasEdgeDetection_v8_0(basedir,subject,level,node_atlas,override,economy,fileprefix,fileSuffix,matrixtype,extended,edgeMethod,edgeSettings,visuals)
% This function performs edge detection or constrast finding, etc... for the eta/dti matrices. Output is always named Edges.
% Needs standard inputs.
%%
% v1.0 11/12/08 initial

global engine

if strcmp(edgeMethod,'oldcanny')
	sigma=edgeSettings(1,1);
	kfactor=edgeSettings(1,2);
	edgefile=[fileprefix '_' fileSuffix '_' edgeMethod '_k' num2str(kfactor) '_sigma' num2str(sigma) '_edge_grids.mat'];
elseif strcmp(edgeMethod,'scale')
	scalelevel=edgeSettings(1,1);
	edgefile=[fileprefix '_' fileSuffix '_' edgeMethod '_' num2str(scalelevel) '_edge_grids.mat'];
elseif strcmp(edgeMethod,'gradientFilter')
	sigma=edgeSettings(1,1);
	magThreshold=edgeSettings(1,2);
	sdThreshold=edgeSettings(1,3);
	NonMaxSupSwitch=edgeSettings(1,4);
	if NonMaxSupSwitch==1
		gradientType='nonMaxSup';
	else
		gradientType='normal';
	end
	edgefile=[fileprefix '_' fileSuffix '_' edgeMethod '_' gradientType '_sigma' num2str(sigma) '_magThres' num2str(magThreshold) '_sdThres' num2str(sdThreshold) '_edge_grids.mat'];
end

if exist(edgefile,'file') == 0 || override==1
	if extended==0
		load([fileprefix '_' fileSuffix '_grid_matrix.mat'],'*_grid_matrix')
		load([fileprefix '_' fileSuffix '_grid_matrix_alt.mat'],'*Mask*')
		switch matrixtype
			case 'eta'
				input_grid_matrix=single(eta_grid_matrix);
				clear eta_grid_matrix;
				inputMaskIndex=etaMaskIndex;
			case 'dti'
				input_grid_matrix=single(dti_grid_matrix);
				clear dti_grid_matrix;
				inputMaskIndex=dtiMaskIndex;
		end
	elseif extended==1
		load([fileprefix '_' fileSuffix '_grid_matrix_alt.mat'],'*GridMatrixExtended','*Mask*')
		switch matrixtype
			case 'eta'
				input_grid_matrix=single(etaGridMatrixExtended);
				clear etaGridMatrixExtended;
			case 'dti'
				input_grid_matrix=single(dtiGridMatrixExtended);
				clear dtiGridMatrixExtended;
		end
	end
	
	[a,b,c]=size(input_grid_matrix); m=c;
	disp('finished loading the input_grid_matrix')

	% Mathworks edge detection:
	if strcmp(edgeMethod,'oldcanny')
		if sigma==1 && kfactor==1
			changeit=0;
		else
			changeit=1;
		end

		input_grid_edge=false(a,b,c);
		for i=1:m
			[input_grid_edge(:,:,i), Ct]=edge(input_grid_matrix(:,:,i),'canny');
			if changeit
				input_grid_edge(:,:,i)=edge(input_grid_matrix(:,:,i),'canny',kfactor*Ct,sigma);
			end
		end
		inputEdges=mean(input_grid_edge,3);
		if engine==7.2
			save(edgefile,'input_grid_edge','Edges','sigma','kfactor')
		else
			save('-v7',edgefile,'input_grid_edge','Edges','sigma','kfactor')
		end

		% Scale/Lindeberg edge detection:
	elseif strcmp(edgeMethod,'scale')
		input_grid_edge=false(a,b,c);
		for i=1:m
			input_grid_edge(:,:,i)=edge(input_grid_matrix(:,:,i),'Lindeberg',scalelevel);
		end
		inputEdges=mean(input_grid_edge,3);
		if engine==7.2
			save(edgefile,'input_grid_edge','Edges','scalelevel')
		else
			save('-v7',edgefile,'input_grid_edge','Edges','scalelevel')
		end

		% Gradient-based "edge" detection:
	elseif strcmp(edgeMethod,'gradientFilter')
		fprintf('making the gradient matrices now\n')
		inputGridGrad=zeros(a,b,c,'single');
		switch gradientType
			case 'normal'
				inputGradX=zeros(a,b,'single');
				inputGradY=zeros(a,b,'single');
				GaussianDieOff = .0001;  % level to which the gaussian should drop, basically zero
				pw = 1:30; % possible widths
				ssq = sigma^2;
				width = find(exp(-(pw.*pw)/(2*ssq))>GaussianDieOff,1,'last');
				if isempty(width)
					width = 1;  % the user entered a really small sigma
				end
				t = (-width:width);
				H=fspecial('gaussian',length(t),sigma); % make the gaussian
				for i=1:m
					fprintf(['working on ' num2str(i) '\n'])
					[inputGradX,inputGradY]=gradient(imfilter(input_grid_matrix(:,:,i),H,'replicate')); % compute gradients
					inputGridGrad(:,:,i)=sqrt((inputGradX.*inputGradX) + (inputGradY.*inputGradY)); % get magnitude
				end			
			case 'nonMaxSup'
				nonMaxRadius=1.5;
				for i=1:m
					fprintf(['working on ' num2str(i) '\n'])
					[grad,or]=canny(input_grid_matrix(:,:,i),sigma); % get magnitude and orientation
					sor=smoothorient(or,1);
					inputGridGrad(:,:,i)=nonmaxsup(grad,sor,nonMaxRadius);
				end
		end
		clear input_grid_matrix;

		gridGradCounts=zeros(256,m,'single');
		gridGradBins=zeros(256,1,'single');

		for i=1:m
			%[gridGradCounts(:,i),gridGradBins(:,1)]=imhist(inputGridGrad(:,:,i),256); % make histograms
			[gridGradCounts(:,i),gridGradBins(:,1)]=hist(reshape(inputGridGrad(:,:,i),a*b,1),[0:1/255:1]); % make histograms
		end
		
		meanGridGradCounts=mean(gridGradCounts,2);
		inputGridGrad(inputGridGrad<magThreshold)=0;
%		gradIndex=find(inputGridSDlist>sdThreshold);
		
		switch matrixtype
			case 'eta'
				etaEdges=mean(inputGridGrad,3);
				Edges=etaEdges;
			case 'dti'
				dtiEdges=mean(inputGridGrad,3);
				Edges=dtiEdges;
		end

%		EdgesSD=zeros(a,b,'single');
%		inputEdgesSD=std(inputGridGrad(:,:,gradIndex),0,3);

		if engine==7.2 && economy==1
			save(edgefile,[matrixtype 'Edges'],'sigma','magThreshold','gridGradCounts','gridGradBins','meanGridGradCounts')
		elseif engine==7.2 && economy==0
			save(edgefile,'inputGridGrad',[matrixtype 'Edges'],'sigma','magThreshold','gridGradCounts','gridGradBins','meanGridGradCounts')
		elseif economy==1
			save('-v7',edgefile,[matrixtype 'Edges'],'sigma','magThreshold','gridGradCounts','gridGradBins','meanGridGradCounts')
		elseif economy==0
			save('-v7',edgefile,'inputGridGrad',[matrixtype 'Edges'],'sigma','magThreshold','gridGradCounts','gridGradBins','meanGridGradCounts')
		end
	end
else
	fprintf([edgefile ' already exists, loading previous results'])
	load(edgefile,[matrixtype 'Edges'])
	switch matrixtype
		case 'eta'
			Edges=etaEdges;
		case 'dti'
			Edges=dtiEdges;
	end
end

if visuals==1
	load(edgefile,[matrixtype 'Edges'],'gridGradCounts','gridGradBins','meanGridGradCounts')
	lastEntry=find(meanGridGradCounts,1,'last');
	[peakGradCountValue,peakGradCountIndex]=max(meanGridGradCounts(2:lastEntry));
	thePeak=gridGradBins(peakGradCountIndex);
	figure;imagesc(gridGradCounts(2:lastEntry,:)')
	figure;stem(gridGradBins(2:lastEntry,1),meanGridGradCounts(2:lastEntry))
	title(['That peak is at ' num2str(thePeak)])
end


