function [node_atlas] = nodeatlas_maker(varargin)
%Modify atlas coordinates to useful format

if nargin<1
    atlas = load('/media/1TB/Pittsburgh_Competition/Subject2/ForCaret/R_full_3mm.border.txt');
else
    atlas = load(varargin{1});
end


node_atlas = zeros(length(atlas(:,1)),8);
node_atlas(:,1:5) = atlas;
X = round(atlas(:,3));
Y = round(atlas(:,4));
Z = round(atlas(:,5));

node_atlas(:,6) = X;
node_atlas(:,7) = Y;
node_atlas(:,8) = Z;

node_atlasname = '/media/1TB/Pittsburgh_Competition/Subject2/ForCaret/R_full_3mm_int_border';
save(node_atlasname,'node_atlas')
end