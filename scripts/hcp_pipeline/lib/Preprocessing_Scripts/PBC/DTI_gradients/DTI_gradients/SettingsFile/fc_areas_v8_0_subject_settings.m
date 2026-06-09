%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Subject settings and switches: 'strings' or #s  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
basedir='/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/SaveGradientTest';     		% where the current data is
scratchdir='/media/1TB/scratch';		% where the scratch drive is (maclightning only)

subject='subject_p00';
level='D1';
prefix='smoothnewaddnormROI_fdt';		% subject or group - corresponds in subdir in /basedir/
mat='matrix2';     	% corresponds to subdir in /basedir/subject/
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
dtiSuffix='rho';  % inserted between standard "fileprefix" and "matrix_s.mat"
dtiRowColumnInput='r'; % are rows ('r') or columns('c') the input nodes (so one node's output is (r,:) or (:,c))
dtiDirection='bi'; % are the values between node x and y the same ('bi'), or are they directed ('uni')

% settings for doing (average) group analysis (for a group of single subject analyses, use fcAcreasGroupBatch_v#.m)
group= 0;	% group study=1, individual=0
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
