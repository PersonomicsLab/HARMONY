function node_atlas_PALS=fcAreasPALSprojector_v7_3(basedir,subject,level,basename,caretSubject,caretSide,group,override)
% given a .border file, this generates and runs the necessary scripts to take results from individual to PALS,
% assuming that spherical registration has already been done

% It also generates a mapping file that gives:
% node #, fidl T88, and original node T88, PALS x-coord, and PALS y-coord

% Run this in the subject's fc_areas dir... through batch.m or directly...

global bin
global engine

deformedCoordAtlas=[basedir '/' subject '/' level '/deformed_' basename '_node_atlas.mat'];
if exist(deformedCoordAtlas,'file') == 0 || override==1
	
	coord=[basename '.border'];
	if group == 0
		% Process the border file through caret_command to transfer to PALS and create a borderproj and flat border on the PALS surfaces
		border_projector_script='fcAreasBorderToPALSconverter.csh';
		system([bin '/' border_projector_script ' ' basedir ' ' subject ' ' level ' ' caretSubject ' ' caretSide ' ' coord]);

	elseif group == 1
		% Just process the border file through caret_command to create a borderproj and flat border on the PALS surfaces
		border_projector_script='fcAreasPALSFidBorderToPALSFlatconverter.csh';
		system([bin '/' border_projector_script ' ' basedir ' ' subject ' ' level ' ' caretSubject ' ' caretSide ' ' coord]);
	end
	
	flatPALSborderfile=['deformed_' coord];
	
	%% Load CARET border(flat) file to obtain 2D coordinates
	convert_border_script='border_converter_v6_2.csh';
	system([bin '/' convert_border_script ' ' subject ' ' flatPALSborderfile ' ' basedir '/' subject '/' level ' 0']);
	
	converted_border=[basedir '/' subject '/' level '/' flatPALSborderfile '.txt']
	fid=fopen(converted_border);
	%node_grid_coordinates=textscan(fid,'%u16%u16%f%f%f');
	node_grid_temp=fscanf(fid,'%g',[5,inf]);
	node_grid_coordinates=cell(1,4);
	for i=1:4
	    node_grid_coordinates{1,i}=node_grid_temp(i,:)';
	end
	fclose(fid);
	system(['rm' ' ' converted_border]);
	
	node_atlas_PALS=single(cell2mat(node_grid_coordinates));
		
	node_atlas_file=[basedir '/' subject '/' level '/deformed_' basename '_node_atlas.txt'];
	fid=fopen(node_atlas_file,'wt');
	for i=1:size(node_atlas_PALS,1)
	    fprintf(fid,'%d %d %f %f\n',node_atlas_PALS(i,:));
	end
	fclose(fid);
		
	if engine==7.2
		save(deformedCoordAtlas,'node_atlas_PALS')
	else
		save('-v7', deformedCoordAtlas,'node_atlas_PALS')
	end
else
	load(deformedCoordAtlas)
end

