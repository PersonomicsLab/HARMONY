function fc_areas_Border_maker_v5_2_continuous(input_matrix,im_thres_value,topCut,thres_mode,color,ColorBins,basename,fileprefix,atlas,subject,level,ROIsize,node_atlas,m)
% Takes a matrix (made by Alex's fc_areas routines) and turns it into a Caret .border .bordercolor pair
%
% inputs are the input_matrix, a threshold value for removing points, either literal or percent of data, the basename for the files, and whether to plot them at the same point, or the fidl point.
% you also have to pass the level, ROIsize, node_atlas, and m
% 7/18/08 1.0 initial
% 8/18/08 1.1 added 'disabled' thresholding option
% 9/02/08 1.2 rescaled to 0-255 instead of 0-63
% 10/28/08 1.3 added percentile function, dependent on percentile.m in bin
% 10/30/08 5.1 added dynamic bin size and you can feed in your own colorscale
% 11/07/08 5.2 added the compressed set, so no more 'black' edges that you can't tell apart...

%% set up the color scaling
if strcmp(color,'hot')
    mat_map=hot(ColorBins);
elseif strcmp(color,'jet')
    mat_map=jet(ColorBins);
elseif strcmp(color,'rjet')
    mat_map_pre=jet(ColorBins);
	mat_map=mat_map_pre(end:-1:1,:);
elseif strcmp(color,'red')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,1)=0:1/(ColorBins-1):1;
elseif strcmp(color,'green')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,2)=0:1/(ColorBins-1):1;
elseif strcmp(color,'blue')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,3)=0:1/(ColorBins-1):1;
elseif strcmp(color,'lines')
	mat_map=[0 0 0;rand((ColorBins-1),3)];
elseif strcmp(color,'lines_roi')
	mat_map=[rand((ColorBins),3)];
elseif strcmp(color,'compressed_red')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,1)=0:1/(ColorBins-1):1;
    mat_map(1:ColorBins,1)=rescale(mat_map(1:ColorBins,1),.5,1);
elseif strcmp(color,'compressed_green')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,2)=0:1/(ColorBins-1):1;
	mat_map(1:ColorBins,2)=rescale(mat_map(1:ColorBins,2),.5,1);
elseif strcmp(color,'compressed_blue')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,3)=0:1/(ColorBins-1):1;
	mat_map(1:ColorBins,3)=rescale(mat_map(1:ColorBins,3),.5,1);
elseif strcmp(color,'compressed_yellow')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,1)=0:1/(ColorBins-1):1;
	mat_map(1:ColorBins,1)=rescale(mat_map(1:ColorBins,1),.5,1);
	mat_map(:,2)=mat_map(:,1);
elseif strcmp(color,'compressed_magenta')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,1)=0:1/(ColorBins-1):1;
	mat_map(1:ColorBins,1)=rescale(mat_map(1:ColorBins,1),.5,1);
	mat_map(:,3)=mat_map(:,1);
elseif strcmp(color,'compressed_cyan')
    mat_map=zeros(ColorBins,3);
    mat_map(1:ColorBins,2)=0:1/(ColorBins-1):1;
	mat_map(1:ColorBins,2)=rescale(mat_map(1:ColorBins,2),.5,1);
	mat_map(:,3)=mat_map(:,2);
elseif isequal(color(find(color=='.',1,'last')+1:end),'mat')
	load(color)
else
	disp('huh? that is not a valid colormap, ask alex to add it for you')
end

%% set up the thresholding

im_max=max(max(input_matrix));
im_min=min(min(input_matrix));
[a,b]=size(input_matrix);
if strcmp(thres_mode,'literal')
    im_thres=im_thres_value;
elseif strcmp(thres_mode,'percent')
    im_thres=im_min+(im_thres_value*im_max-im_min);
	disp(['that percent detected gives a threshold of ' num2str(im_thres)]);
elseif strcmp(thres_mode,'percentile')
	im_thres=percentile(reshape(input_matrix,a*b,1),im_thres_value);
	disp(['that percentile gives a threshold of ' num2str(im_thres)]);
elseif strncmp(thres_mode,'disabled',7)
    im_thres=im_min-1; %kludgy, but should work, right?
else
	disp('huh? that is not a valid thresholding mode, ask alex to add it for you')
end

%% rescale input_matrix to a ColorBins length entry version
if topCut<im_max
	inputMatrixCrewCut=input_matrix;
	inputMatrixCrewCut(inputMatrixCrewCut>topCut)=topCut;
	input_matrix_255=round(rescale(inputMatrixCrewCut,1,ColorBins));
else
	input_matrix_255=round(rescale(input_matrix,1,ColorBins));
end

%% write the data to a .border file

fido=fopen([basename '.border'],'w');

fprintf(fido,'BeginHeader\n');
fprintf(fido,'caret-version 5.5\n');
fprintf(fido,'configuration_id FIDUCIAL\n');
fprintf(fido,'encoding ASCII\n');
fprintf(fido,'EndHeader\n');
fprintf(fido,'%g\n',m);

for k=1:m
    i=node_atlas(k,2)+1;
    j=node_atlas(k,1)+1;
    if (input_matrix(i,j)>im_thres)
        %fprintf(fido,'%g 1 %s_%s_%03.3u_Grid_%g_%g 25.000000 1.000000 0.000000 0.000000\n',k-1,subject,level,input_matrix_255(i,j),j-1,i-1);
        fprintf(fido,'%g 1 %s_%s_%03.3u_Grid_%g_%g 25.000000 %6.4g 0.000000 0.000000\n',k-1,subject,level,input_matrix_255(i,j),j-1,i-1,input_matrix(i,j));
        fprintf(fido,'0.000000 0.000000 0.000000\n');
        if strcmp(atlas,'real')
            fprintf(fido,'0 0 %g %g %g 0.000000\n',node_atlas(k,3),node_atlas(k,4),node_atlas(k,5));
        elseif strcmp(atlas,'fidl')
            fprintf(fido,'0 0 %g %g %g 0.000000\n',node_atlas(k,6),node_atlas(k,7),node_atlas(k,8));
        end
    end
end
fclose(fido);

%% writing the data to a .bordercolor file for this level/colorscale combo

borderColorScaleFile=[fileprefix '_' color '_' num2str(ColorBins) '.bordercolor'];
fido=fopen(borderColorScaleFile,'w');

fprintf(fido,'BeginHeader\n');
fprintf(fido,'caret-version 5.5\n');
fprintf(fido,'encoding ASCII\n');
fprintf(fido,'EndHeader\n');
mat_map_255=round(rescale(mat_map,0,255));
for i=1:size(mat_map_255,1)
	fprintf(fido,'%s_%s_%03.3u_Grid %g %g %g %g 0\n',subject,level,i,mat_map_255(i,1),mat_map_255(i,2),mat_map_255(i,3),ROIsize);
end
fclose(fido);
end
