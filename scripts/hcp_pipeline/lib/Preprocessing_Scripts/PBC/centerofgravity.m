function [centerimage] = centerofgravity(varargin)

volumedir = '/media/1TB/Connectome_Project/Glasser_07_14_09_Pilot/ForFreeSurfer/';
volume = 'finalcluster_kmeans_init128_2.55_fcMRI_fDTI_iDTI_avg_wt5.1673_matrix2_3mmROIs_rho.mat'; 
%VOI = niigzopen([volumedir '/' volume]);
VOI = load([volumedir '/Results/L_fcMRIDay1_fDTI_iDTI_Combined/' volume]);
%centerimage = VOI;

%image = VOI.img;
image = VOI.finalclusters;

%centerimage.img = zeros(size(image));
centerimage = zeros(size(image));

numregions = max(max(max(image)));

coord  = zeros(numregions,3);
for i = 9:numregions
    
    ROI = find(image==i);
    %[X,Y,Z] = ind2sub(size(image),ROI);
    [X,Y] = ind2sub(size(image),ROI);
    avgX = round(mean(X));
    avgY = round(mean(Y));
    %avgZ = round(mean(Z));
    distance = sqrt((avgY - node_atlas.node_atlas(:,1)).^2 + (avgX - node_atlas.node_atlas(:,2)).^2);
    node(i) = find(distance==min(distance));
    
    %centerimage.img(avgX+1,avgY+1,avgZ+1) = i;
    centerimage(avgX,avgY) = i;
    
    coord(i,1) = avgX;
    coord(i,2) = avgY;
    %coord(i,3) = avgZ;
    
end

centerimagename = [volumedir '/ROIs/parcel_centers_flatmap_glasser'];
coordname = [volumedir '/parcel_centers_flatmap_coords_glasser'];
nodename = [volumedir '/parcel_centers_flatmap_node_glasser'];
%niigzsave(centerimage,centerimagename);
save(centerimagename,'centerimage');
save(coordname,'coord');
save(nodename,'node');

end1