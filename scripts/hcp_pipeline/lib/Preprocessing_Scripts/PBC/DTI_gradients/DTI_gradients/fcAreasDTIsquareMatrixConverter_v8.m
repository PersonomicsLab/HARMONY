function fcAreasDTIsquareMatrixConverter_v8(dtiSuffix,node_atlas,m,rc,direction,override,fileprefix,trim_edges,degradation,extension)
% This function reforms the dti matrix into a 3d form.
% Needs standard inputs.
%%
% v1.0 11/12/08 initial
% v6.1 12/05/08 added blurring function and moved stuff to masks.mat

global bin
global basedir
global scratchdir
global engine


% combine the matrices
if exist([fileprefix '_' dtiSuffix '_grid_matrix.mat'],'file') == 0 || override==1
	if exist([fileprefix '_' dtiSuffix '.mat'],'file') == 2
		load([fileprefix '_' dtiSuffix '.mat'],'ROI_matrix')
		% reform into a 3D matrix (gridX,gridY,#) (node_atlas contains col_row ... for matlab need row,col
		disp('reforming the matrix')
		dti_grid_matrix=zeros(max(node_atlas(:,2))+1,max(node_atlas(:,1))+1,m,'single');
		[a,b,c]=size(dti_grid_matrix);
		for i=1:m
			switch direction
				case 'bi'
					for j=i:m
						switch rc
							case 'r'
								dti_grid_matrix(node_atlas(j,2)+1,node_atlas(j,1)+1,i)=ROI_matrix(i,j);
								dti_grid_matrix(node_atlas(i,2)+1,node_atlas(i,1)+1,j)=ROI_matrix(i,j);
							case 'c'
								dti_grid_matrix(node_atlas(j,2)+1,node_atlas(j,1)+1,i)=ROI_matrix(j,i);
								dti_grid_matrix(node_atlas(i,2)+1,node_atlas(i,1)+1,j)=ROI_matrix(j,i);
						end
					end
				case 'uni'
					for j=1:m
						switch rc
							case 'r'
								dti_grid_matrix(node_atlas(j,2)+1,node_atlas(j,1)+1,i)=ROI_matrix(i,j);
								dti_grid_matrix(node_atlas(i,2)+1,node_atlas(i,1)+1,j)=ROI_matrix(i,j);
							case 'c'
								dti_grid_matrix(node_atlas(j,2)+1,node_atlas(j,1)+1,i)=ROI_matrix(j,i);
								dti_grid_matrix(node_atlas(i,2)+1,node_atlas(i,1)+1,j)=ROI_matrix(j,i);
						end
					end
			end
		end
		if engine==7.2
			save([fileprefix '_' dtiSuffix '_grid_matrix.mat'],'dti_grid_matrix')
		elseif engine>7.2
			save('-v7',[fileprefix '_' dtiSuffix '_grid_matrix.mat'],'dti_grid_matrix')
		else
			save('-v6',[fileprefix '_' dtiSuffix '_dti_grid_matrix.mat'],'dti_grid_matrix')
		end
	end
else
	load([fileprefix '_' dtiSuffix '_grid_matrix.mat'])
end
 
% Make some useful masks
if exist([fileprefix '_' dtiSuffix '_grid_matrix_alt.mat'],'file') == 0 || override==1
	fprintf('making masks...\n')
	dti_matrix_mask=sum(dti_grid_matrix,3);
	dti_matrix_mask(dti_matrix_mask~=0)=1;
	dtiOrigMask=dti_matrix_mask;
	if trim_edges==0
		dtiMask=dti_matrix_mask;
	elseif trim_edges==1
		se=[0 1 0; 1 1 1; 0 1 0];
		dtiMask=imerode(dti_matrix_mask,se);
	elseif trim_edges==2
		se=ones(3,3);
		dtiMask=imerode(dti_matrix_mask,se);
	elseif trim_edges==3
		se=[0 0 1 0 0; 0 1 1 1 0; 1 1 1 1 1; 0 1 1 1 0; 0 0 1 0 0];
		dtiMask=imerode(dti_matrix_mask,se);
	end
	dtiMaskIndex=find(dtiMask);
	
	fprintf('making extended version, this will take a while...\n');
	[a,b,c]=size(dti_grid_matrix);
	dtiGridMatrixExtended=zeros(a,b,c,'single');
	for j=1:c
		if rem(j,100)==0
			fprintf('extending page: <%s>\n',num2str(j))
		end
		dtiGridMatrixExtended(:,:,j)=fcAreasGridZeroReplacer_v6_1(dti_grid_matrix(:,:,j),degradation,extension);
	end
	if engine==7.2
		save([fileprefix '_' dtiSuffix '_grid_matrix_alt.mat'],'dtiGridMatrixExtended','dtiMask','dtiOrigMask','dtiMaskIndex')
	elseif engine>7.2
		save('-v7',[fileprefix '_' dtiSuffix '_grid_matrix_alt.mat'],'dtiGridMatrixExtended','dtiMask','dtiOrigMask','dtiMaskIndex')
	else
		save('-v6',[fileprefix '_' dtiSuffix '_grid_matrix_alt.mat'],'dtiGridMatrixExtended','dtiMask','dtiOrigMask','dtiMaskIndex')
	end
else
	disp([fileprefix '_' dtiSuffix '_grid_matrix_alt.mat already exists... skipping']);
end
	

   