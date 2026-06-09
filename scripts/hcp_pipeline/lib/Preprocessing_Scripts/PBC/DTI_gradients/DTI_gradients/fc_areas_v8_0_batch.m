function fc_areas_v8_0_batch(in,basedir,subject,prefix,mat,dtiSuffix,NA_Name)
% This is the new controller script for doing distributed eta_calc for fc_areas analysis...
% Created by Alex Cohen and friends
%
% Available options:
% in=='s' % setup operation (can be done on petsun# or maclightning)
% in== #s % eta calculation on the xgrid operation (can be done on petsun#, macs, maclightning, or petXgrid-ask alex)
% in=='c' % combine xgrid results operation (can be done on petsun#, macs, or maclightning)
% in=='d' % import dti results that are stored in a .mat file as a 2D matrix labeled dti_matrix_s (can be done on anything)
% in=='z' % 4dfp to z-map extraction operation (can be done only on maclightning...and maybe petcn4-untested)
% in=='Z' % 4dfp to metric projection operation (can be done only on maclightning)
% in=='b' % z-map area definition operation (can be done only on maclightning...and maybe petcn4-untested)
% in=='e' % edge detection operation (different methods can be done only on petsun# or maclightning for now)
% in=='a' % area definition operation (can be done on maclightning or petcn4)
% in=='p' % fc-MRI common peak (adripeaks) operation (can be done on petsun#...and maybe maclightning)
% in=='x' % grid to 4dfp extraction/exporter operation (can be done on anything)
% in=='l' % load matrices operation for further analysis (can be done on anything)
%
% Changelog
% v1		-	original piecemeal code
% v2		-	xgrid compatible code, use xgrid_matlab.sh to run, and xgridlist_full.txt to gridstuff
% v3		-	can do either individual subjects or groups of subjects (eta's calculated on group avg. z-map)
% v3.1		-	linux/octave compatible code (check edge detection and fidl/func code)
% v3.2.4	-	added unique identifier for group average R-maps and switch to turn off verification step
% v3.3		-	made the group 1/0 switch alot easier to code using 'fileprefix' consistency
% v3.4		-	added the area finder code, didn't break anything else
% v3.5		-	added 4dfp to grid converter, saves as .mat and outputs border/bordercolor pair
% v3.6		-	added hotspot finder code for functional grids and cleaned up significantly
% v3.6.1	-	area_finder is now hotspot_finder, and returns lists of points
% v3.7		-	added printer/visuals switches, analyze zmaps positive and negative range separately
% v3.7.1	-	added more visuals stuff to the 'z' switch, compare orignial +/- maps to points
% v3.8		-	added abs. value to 'z' switch, 'l' switch to view final matrices, and an override switch to force .mat creation
% v3.9		-	added peak_finder switch 'p' to find common peaks of fc-MRI correlation.
% v3.10		-	added grid_4dfp switch 'x' to send grid data to 4dfp format
% v3.10.	-	small updates, you can now disable ROI making if you just need Correls, fixed some 'p' option problems, etc...
% v3.11		-	changed setup to include a count of voxels for each ROI made, will slow setup, but I need to know...
% v4.0		-	new node_atlas/fileprefix convention. timecourses can be elsewhere. added ROI Nimage creator and create/destroy option in 's'
% v4.1		-	changed zmap_descriptor, cleaned up some code, 'b' option (zmap blobs) is now available, but needs manual intervention
% v4.2		-	making Correl maps is now split into multiple threads (Correl_splitnumber); keep threads < cores of machine you're on
% v4.2.1	-	cleaned up the create/destroy code and added a -10 option to destroy the individual zmaps for groups, but not the group avg.
% v4.2.2	-	fixed the case where one of the maps wasn't made for some of the subjects, now uses the shortest sub_node_atlas for group
% v4.3		-	theoretically fixed the override switch for a whole bunch of places
% v4.4		-	changed the process for making a group average to account for the situation where a correl is not made for some of the subjects
% v4.4.1	-	fixed the new group averaging, was making m copies for map #1
% v5.0		-	made the option of putting the settings in a stand-alone file: fc_areas_v5_0.m and updated the bordermaker script ('e' and 'a' only)
% v5.1		-	added a colorbin size 64,128,256, etc... to bordermaker.m
% v5.2		-	added making 4dfp from clicked borderpoints in Caret, under option 'x', needs settings too.
% v5.3		-	pruned out code I don't use, added gradient-based 'edge' detection.
% v6.0		-	remodularized code through edge detection, new postxgridprocessing and edgedetection code.
% v6.1		-	added economy switch (does not keep big intermediates) and added blurring to the gradient 'edge' detection, and some processings
% v6.2		-	added appropriate -v7/-v6 switchs for saving .mat files. Added auto-registering (edge) borders to PALS, only on machines with CARET...
% v7.0		-	split subject and method settings into two files to enable group batches of new settings using fcAreasDistributed.m
% v7.1		-	updated fMRI to grid and metric code 'z' switch, etc...
% v7.2		-	added scratch disk path, only improves if running on maclightning
% v7.3		-	made some improvements to scratch drive usage, reorganized edge detection, and allowed for normal group processing again
% v8.0		-	made compatible with the new parent Processing script, and added the 'd' option for importing dti results
%%

script_version='8_0';

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%global bin
%global basedir
%global scratchdir
[a,startTime]=system('date');startTime

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% I'M GOING TO LOAD SETTINGS FROM fc_areas_v#_subject_settings.m and fc_areas_v#_method_settings.m IF IN THE CURRENT DIRECTORY %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
settingsfile=['fc_areas_v' script_version '_subject_settings'];
if exist([settingsfile '.m'],'file') == 2
	fprintf(' Loading subject settings from file: <%s.m>\n',settingsfile);
	eval(settingsfile);
else
	fprintf(' Loading subject settings from within the fc_areas_v%s.m\n',script_version);
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			%%%%%%%%%%% LET ME SAY THAT AGAIN: IF THERE'S A SUBJECT SETTINGS FILE, THESE SETTINGS DO NOT GET USED %%%%%%%%%%%%%%%%%%
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Subject settings and switches: 'strings' or #s  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			%basedir='/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface_Results_surface_pd/';     		% where the current data is
			scratchdir='/media/1TB/scratch';		% where the scratch drive is (maclightning only)
			
			%subject='subject_p00';		% subject or group - corresponds in subdir in /basedir/
			level='full';     	% corresponds to subdir in /basedir/subject/
            %prefix='sfdt';		% subject or group - corresponds in subdir in /basedir/
            %mat='matrix2';     	% corresponds to subdir in /basedir/subject/
			coord='TEMPLATE';     	% border or coord file in /basedir/subject/level/
			tcdir=['/data/cn3/alex/fc_areas/' subject '/Timecourses'];     	% where the timecourses are
			day='TEMPLATE';		% this gets plugged into timecourseprefix to make the name of the timecourse file
			timecourseprefix=[subject '_d' day];     	% this is what goes before "_all_sliced.4dfp.img"
			ROIsize='3';		% the size of the ROIs you want, this is diameter in mm (usually 3 or 6mm)
			Correl_blocks='TEMPLATE';		% how many blocks to divide the Correl job into, corresponds to available cores
			eta_blocks=24;		% how many blocks to divide the eta grid into, corresponds to gridstuffer list
			
			% settings for registering to the PALS atlas
			caretSubject='TEMPLATE';		% the subject name from caret is usually different
			caretSide='TEMPLATE';		% usually just 'LEFT' or 'RIGHT'
			
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Less common settings: task/dti data and group/individual study  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			
			% settings for fMRI to fcMRI analysis (this is for creating metrics or grids...):
			zdir=[basedir '/' subject '/' 'fMRI'];		% where the zmaps are for 4dfp_to_grid
			task={'saccade'; 'saccade'; 'absconc'};		% subdirs under zdir for each map
			zfiles={['d1_saccade_avgzstat_333_t88_fwhm1.0']; ...
					['d2_saccade_avgzstat_333_t88_fwhm1.0']; ...
					['time_zstat_333_t88']};
			
			% settings for DTI data importation and gradient analysis (needs to start as .mat file with 2D mxm matrix named dti_matrix_s):
			%dtiSuffix='rho';  % inserted between standard "fileprefix" and "matrix_s.mat"
			dtiRowColumnInput='r'; % are rows ('r') or columns('c') the input nodes (so one node's output is (r,:) or (:,c))
			dtiDirection='bi'; % are the values between node x and y the same ('bi'), or are they directed ('uni')
			
			% settings for doing (average) group analysis (for a group of single subject analyses, use fcAcreasGroupBatch_v#.m)
			group=0;	% group study=1, individual=0
			global subgroup_name
			subgroup_name='TEMPLATE';	% what group is this?
			if group == 1
				clear tcdir;
				% the vc# for each subject (files can be in one folder or vc# subfolders, but must end with _all_sliced...)
				switch subgroup_name
			
					case '40VISIONadults'
						base_tcdir='/data/cn3/steven/ParietalFuncAreas/average_01/Timecourses';
						pre='average_01_';
						timecourseprefix={[pre 'vc14345']; [pre 'vc14522']; [pre 'vc14523']; [pre 'vc14524']; [pre 'vc14579']; ...
						[pre 'vc14612']; [pre 'vc14646']; [pre 'vc14647']; [pre 'vc14823']; [pre 'vc14824']; [pre 'vc15013']; ...
						[pre 'vc15141']; [pre 'vc15142']; [pre 'vc15323']; [pre 'vc15324']; [pre 'vc18631']; [pre 'vc18918']; ...
						[pre 'vc18977']; [pre 'vc18978']; [pre 'vc18985']; [pre 'vc19015']; [pre 'vc19064']; [pre 'vc19090']; ...
						[pre 'vc19107']; [pre 'vc19233']; [pre 'vc19253']; [pre 'vc19254']; [pre 'vc19255']; [pre 'vc19271']; ...
						[pre 'vc19274']; [pre 'vc19282']; [pre 'vc19310']; [pre 'vc19319']; [pre 'vc19792']; [pre 'vc19942']; ...
						[pre 'vc19943']; [pre 'vc20131_20266']; [pre 'vc20179']; [pre 'vc20259']; [pre 'vc20328']};
						for i=1:size(timecourseprefix,1)
							tcdir{i,1}=base_tcdir;		% timecourses are in one directory
						end
			
					case '34TRIOadults'
						base_tcdir='/data/cn3/steven/ConnectivityPreprocess';
						timecourseprefix={'vc28065';'vc28093'; 'vc28143'; 'vc28144'; 'vc28145'; 'vc28181'; 'vc28182'; ...
						'vc28226'; 'vc28263'; 'vc28266'; 'vc28267'; 'vc28293'; 'vc28294'; 'vc28311'; 'vc28384'; 'vc28385'; ...
						'vc28428'; 'vc28478'; 'vc28517'; 'vc28518'; 'vc28610'; 'vc28611'; 'vc28612'; 'vc28650'; 'vc28695'; ...
						'vc28696'; 'vc28912'; 'vc28913'; 'vc29062'; 'vc29169'; 'vc29173'; 'vc29185'; 'vc29186'; 'vc29187'};
						for i=1:size(timecourseprefix,1)
							tcdir{i,1}=[base_tcdir '/' timecourseprefix{i,1}];		% timecourses are in subfolders
						end
				end
			end
						
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

settingsfile=['fc_areas_v' script_version '_method_settings'];
if exist([settingsfile '.m'],'file') == 2
	fprintf(' Loading method settings from file: <%s.m>\n',settingsfile);
	eval(settingsfile);
else
	fprintf(' Loading method settings from within the fc_areas_v%s.m\n',script_version);
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			%%%%%%%%%%% LET ME SAY THAT AGAIN: IF THERE'S A METHOD SETTINGS FILE, THESE SETTINGS DO NOT GET USED %%%%%%%%%%%%%%%%%%%
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Method settings: flow control and how to do edge detection, etc...  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
			bin=['/data/cn3/alex/fc_areas/bin']; path(path,bin);     	% where the scripts are
			
			useScratch=1;		% Shall I write the Correl maps to the scratch drive (1) or just keep them local (0)
			keepROIs=1;			% Shall I keep the ROI files? keep(default)=1, remove after making Correls (or just remove)=0
			keepCorrels=1;		% Shall I keep the Correl maps? keep(default)=1, remove(single or avg)=0, remove group subs=-1
			verify_maps=1;		% Shall I verify the Correl maps and make a node_atlas_trunc?
			override=0;			% Shall I always overwrite saved process .mat files? doesn't apply to checked all sections yet.
			economy=1;			% Shall I NOT save large intermediates? only applies to edge detection right now.
			visuals=0;			% Shall I open figures and show you things?
			printer=1;			% Shall I print data to border/bordercolor files?
			borderProject=1;	% should I project borders?
			quit_script=1;		% Shall I quit when done, or stay in matlab/octave?
			
			trim_edges=0; % turn this on if the matrix does not fill the rectangle and you want to trim back into 'edge' the brain.
			extended=1; % turn this on to fill in the zeros of the rectangle with blurred values from the 'edge' of the brain.
			degradation=1; % the fractional dropoff for each level away from the brain; 1=constant.
			extension=1; % how large to extend the matrix beyond the current size, usually 1 (not sure if this does much yet...)
			wholeBrainMaskName='glm_atlas_mask_333';
			
			% edge detection settings:
			
			%edgeMethod='oldcanny';
			%sigma=1; % Blur
			%kfactor=1; % Less = more edges
			
			edgeMethod='gradientFilter';
			sigma=.25; % Blur
			magThreshold=0;
			sdThreshold=0;
			
			%edgeMethod='scale';
			scaleLevel=3;
			
			edgeBottomCut=0.01; % values below which I want aliased to min
			edgeTopCut=0.25; % value above which I want aliased to max
			edgeThresMode='disabled'; % how to threshold, look in border_marker for details
			edgeColor='jet'; % colorscale
			edgeColorBins=64; % how many bins to have between edge_im_thres_value and edgeTopCut
			
			dtiBottomCut=0; % values below which I want aliased to min
			dtiTopCut=15; % value above which I want aliased to max
			dtiThresMode='disabled'; % how to threshold, look in border_marker for details
			dtiColor='jet'; % colorscale
			dtiColorBins=64; % how many bins to have between edge_im_thres_value and edgeTopCut
			
			% edge-->area settings:
			e_area_bluramount=.25; % sigma of the gaussian blur kernal
			e_area_maxtopind=50; % max number of peaks to keep
			e_area_max_z_thres=.90; % peaks must be larger than
			e_area_dist_threshold=4; % distance between peak in pixels
			e_area_peak_dropoff=.90; % percentage of peak for extent
			e_area_peak_cutoff=.8; % absolute level for extent
			e_area_max_blob_size=4; % max allowed radius of blobs
			e_area_min_blob_size=4; % min # of pixels to be a blob
			
			% settings are similar to peak_4dfp options
			s_preblur='3';
			n_number='100';
			v_peakz='-15to15';
			d_distance='6';
			o_radius='3';
			cutoff='100'; % to trim from the top (usually the autocorrelation peak)
			%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

setup=0;
eta_calc=0;
eta_combine=0;
dti_convert=0;
fMRI_zmap_extract=0;
fMRI_zmap_project=0;
fMRI_zmap_blobs=0;
edge_detection=0;
area_finder=0;
peak_finder=0;
grid_4dfp=0;
matrix_loader=0;

switch in 
	case 's' % setup operation (can be done on petsun# or petlin#)
		setup=1;
	case 'c' % combine operation (can be done on petsun#, macs, or petlin#)
		eta_combine=1;
	case 'd' % import dti results that are stored in a .mat file as a 2D matrix labeled dti_matrix_s (can be done on anything)
		dti_convert=1;
	case 'z' % 4dfp map extraction operation (can be done only on linux/octave...and maybe petcn4-untested)
		fMRI_zmap_extract=1;
	case 'Z' % 4dfp map extraction operation (can be done only on linux/octave...and maybe petcn4-untested)
		fMRI_zmap_project=1;
	case 'b' % z-map area definition operation (can be done only on linux/octave...and maybe petcn4-untested)
		fMRI_zmap_blobs=1;
	case 'e' % edge detection operation (can be done only on petsun# for now)
		edge_detection=1;
	case 'a' % area definition operation (can be done only on linux/octave...and maybe petcn4-untested)
		area_finder=1;
	case 'p' % fc-MRI common peak operation (can be done on petsun#...and maybe octave/linux)
		peak_finder=1;
	case 'x' % grid to 4dfp extraction/exporter operation (can be done on anything)
		grid_4dfp=1;
	case 'l' % load matrices operation (can be done on anything)
		matrix_loader=1;
	otherwise
		if isnumeric(in) % xgrid operation (can be done on petsun#, macs, petlin#, or petXgrid-ask alex)
			eta_calc=1;
		else
			disp('I do not recognize that setting. Are you sure you know how to use this?')
			if quit_script==1
				quit
			end
		end
end

%justFilePath=[basedir '/' subject '/' level];
justFilePath=[basedir];
if group == 0
	justFilePrefix=[prefix '_' mat '_' num2str(ROIsize) 'mmROIs'];
	fileprefix=[justFilePath '/' justFilePrefix];
	nodeAtlasFile=[justFilePath '/' subject '_' level '_' num2str(ROIsize) NA_Name];
elseif group == 1
	justFilePrefix=[subject '_' level '_' num2str(ROIsize) 'mmROIs' '_' subgroup_name];
	fileprefix=[justFilePath '/' justFilePrefix];
	nodeAtlasFile=[fileprefix '_group_node_atlas.mat'];
end

if useScratch==1
	ROIdir=[scratchdir '/' subject '/ROIs'];
	Correldir=[scratchdir '/' subject '/Correls'];
else
	ROIdir=[basedir '/' subject '/ROIs'];
	Correldir=[basedir '/' subject '/Correls'];
end

global engine
engine=version;
engine=str2double(engine(1:3));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% generate ROIs and R-maps
if setup==1
	[node_atlas,Correl_filename]=fcAreasPreprocessing_v7_3(subject,level,override,useScratch,coord,group,tcdir,timecourseprefix,fileprefix,nodeAtlasFile,ROIsize,Correl_blocks,verify_maps);
else
	load(nodeAtlasFile,'node_atlas','Correl_filename')
	m=size(node_atlas,1);
end





%% import DTI results into grid_matrix format and calculate boundaries in one step
if dti_convert==1
	fcAreasDTIsquareMatrixConverter_v8(dtiSuffix,node_atlas,m,dtiRowColumnInput,dtiDirection,override,fileprefix,trim_edges,degradation,extension);
    if strcmp(edgeMethod,'oldcanny')
        edgeSettings=[sigma kfactor];
    elseif strcmp(edgeMethod,'gradientFilter')
        edgeSettings=[sigma magThreshold sdThreshold NonMaxSupSwitch];
    elseif strcmp(edgeMethod,'scale')
        edgeSettings=scaleLevel;
    end
    %dtiEdges=fcAreasEdgeDetection_v8_1(basedir,subject,level,node_atlas,override,economy,fileprefix,dtiSuffix,'dti',extended,edgeMethod,edgeSettings,visuals);
    dtiEdges=fcAreasEdgeDetection_v8_1(basedir,subject,level,node_atlas,override,0,fileprefix,dtiSuffix,'dti',extended,edgeMethod,edgeSettings,visuals);

    
    % mask the edges before outputting if needed
	if trim_edges~=0
		load([fileprefix '_' dtiSuffix '_grid_matrix_alt.mat'],'dtiMask')
		dtiEdges=dtiEdges.*dtiMask;
	end
    
    inputMatrix=dtiEdges;
    inputTopCut=dtiTopCut;
    inputBottomCut=dtiBottomCut;
    inputMatrix(inputMatrix>inputTopCut)=inputTopCut;
    inputMatrix(inputMatrix<inputBottomCut)=inputBottomCut;

    % Send the values to border/bordercolor files and also project to PALS
    if printer==1
        inputThresMode=dtiThresMode;
        inputColor=dtiColor;
        inputColorBins=dtiColorBins;
        if NonMaxSupSwitch==1
			gradientType='nonMaxSup';
		else
			gradientType='normal';
		end
        basename=[justFilePrefix '_' dtiSuffix '_' edgeMethod '_' gradientType '_sigma' num2str(sigma) '_magThres' num2str(magThreshold) '_sdThres' num2str(sdThreshold) '_' num2str(inputBottomCut) '_to_' num2str(inputTopCut) '_colorBins' num2str(inputColorBins)];
        atlas='real';
        fc_areas_Border_maker_v5_2(inputMatrix,inputBottomCut,inputTopCut,inputThresMode,inputColor,inputColorBins,[justFilePath '/' basename],fileprefix,atlas,subject,level,ROIsize,node_atlas,m);
    	if borderProject==1
    		Edges_atlas_PALS=fcAreasPALSprojector_v7_3(basedir,subject,level,basename,caretSubject,caretSide,group,override);
    	end
    end
end


[a,endTime]=system('date');endTime
%% exit out of the program
%if quit_script==1
%	quit
%end

