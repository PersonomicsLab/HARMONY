function [node_atlas] = nodeatlas_maker_batch_mid(dir,Hemisphere)
%Modify atlas coordinates to useful format

atlas = load([dir '/FromAlex/' Hemisphere '_full_3mm_Midthickness.border.txt']);


node_atlas = zeros(length(atlas(:,1)),8);
node_atlas(:,1:5) = atlas;
X = round(atlas(:,3));
Y = round(atlas(:,4));
Z = round(atlas(:,5));

node_atlas(:,6) = X;
node_atlas(:,7) = Y;
node_atlas(:,8) = Z;

node_atlasname = [dir '/FromAlex/' Hemisphere '_full_3mm_intM_border'];
save(node_atlasname,'node_atlas')
end