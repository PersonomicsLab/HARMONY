function [dti_grid_matrix] = grid_maker(varargin)


if nargin<1
    atlas = load('/media/1TB/Pittsburgh_Competition/Subject1/ForCaret/L_full_3mm_int_border');
else
    atlas = load(varargin{1});
end

if nargin<2
    fdt_matrix = load('/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/sfdt_matrix2_3mmROIs_rho');
else
    fdt_matrix = load(varargin{2});
end


node_atlas = atlas.node_atlas;
fdt = fdt_matrix.squareROI_matrix;
m = length(node_atlas(:,1));
dti_grid_matrix = zeros(max(node_atlas(:,2))+1,max(node_atlas(:,1)+1),m,'single');

for i = 1:m
    
    for j = 1:m
        
        dti_grid_matrix(node_atlas(j,2)+1,node_atlas(j,1)+1,i) = fdt(i,j);
        %dti_grid_matrix(node_atlas(j,2)+1,node_atlas(j,1)+1,j) = fdt_matrix(i,j);
    end
end

dti_grid_matrix_name = '/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/grid_sfdt_matrix2_3mmROIs_rho';
save(dti_grid_matrix_name,'dti_grid_matrix')
end