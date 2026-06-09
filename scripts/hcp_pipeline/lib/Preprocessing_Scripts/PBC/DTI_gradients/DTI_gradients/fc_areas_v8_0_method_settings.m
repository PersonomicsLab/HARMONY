%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  Method settings: flow control and how to do edge detection, etc...  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
bin=['/media/1TB/Pittsburgh_Competition/PBC/DTI_gradients']; path(path,bin);     	% where the scripts are

useScratch=1;		% Shall I write the Correl maps to the scratch drive (1) or just keep them local (0)
keepROIs=1;			% Shall I keep the ROI files? keep(default)=1, remove after making Correls (or just remove)=0
keepCorrels=1;		% Shall I keep the Correl maps? keep(default)=1, remove(single or avg)=0, remove group subs=-1
verify_maps=1;		% Shall I verify the Correl maps and make a node_atlas_trunc?
override=0;			% Shall I always overwrite saved process .mat files? doesn't apply to checked all sections yet.
economy=0;			% Shall I NOT save large intermediates? only applies to edge detection right now.
visuals=0;			% Shall I open figures and show you things?
printer=1;			% Shall I print data to border/bordercolor files?
borderProject=0;	% should I project borders?
quit_script=1;		% Shall I quit when done, or stay in matlab/octave?

trim_edges=0; % turn this on if the matrix does not fill the rectangle and you want to trim back into 'edge' the brain.
extended=1; % turn this on to fill in the zeros of the rectangle with blurred values from the 'edge' of the brain.
degradation=1; % the fractional dropoff for each level away from the brain; 1=constant.
extension=1; % how large to extend the matrix beyond the current size, usually 1 (not sure if this does much yet...)
wholeBrainMaskName='glm_atlas_mask_333';

% edge detection settings:

%Uncomment these lines and comment edgeMethod and sigma
%edgeMethod='oldcanny';
%sigma=1.5; % Blur
%kfactor=0.75; % Less = more edges

edgeMethod='gradientFilter';
sigma=.85; % Blur
magThreshold=0;
sdThreshold=0;
NonMaxSupSwitch=0;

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

% settings are similar to peak_4dfp options
adripeakSpreblur='3';
adripeakNnumber='100';
adripeakVpeakz='-2to2';
adripeakDdistance='10';
adripeakOradius='5';
adripeakAcutoff='40'; % to trim from the top (usually the autocorrelation peak)
adripeakBottomCut=0;
adripeakTopCut=20;
adripeakThresMode='disabled';
adripeakColor='jet';
adripeakColorBins=64;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
