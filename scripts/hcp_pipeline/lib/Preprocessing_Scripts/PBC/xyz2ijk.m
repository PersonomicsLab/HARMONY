function [IJK] = xyz2ijk(varargin)
%Convert from coordinates to voxel values

if nargin<1
    atlas = load('/media/1TB/Pittsburgh_Competition/FromAlex/new_node_atlases/subject_p02_D1_PALS_R_full_3mm_3mmROIs_node_atlas_trunc');
else
    atlas = load(varargin{1});
end

if nargin<2
    image = niigzopen('/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/PC_Subject13');
else
    image = niigzopen(varargin{2});
end

if nargin<3
    IJKname = '/media/1TB/Pittsburgh_Competition/Subject3/ForFreeSurfer/Results/R_FreeSurferWhiteMatterSurface3_Results_pd/IJKfromXYZ_3mm_fcconvert';
else           
    IJKname = varargin{3};
end

if nargin<4
    coord = niigzopen('/media/1TB/Pittsburgh_Competition/Subject3/ForFreeSurfer/Results/R_FreeSurferWhiteMatterSurface3_Results_pd/coords_for_fdt_matrix2');
else
    coord  = niigzopen(varargin{4});
end


IJKcoord = coord;

%Get coordinate values
X = atlas.node_atlas(:,6);
Y = atlas.node_atlas(:,7);
Z = atlas.node_atlas(:,8);

%Get image origin displacement and voxel size
Xorg = image.hdr.hist.srow_x(4);
Yorg = image.hdr.hist.srow_y(4);
Zorg = image.hdr.hist.srow_z(4);

Xdim = image.hdr.dime.pixdim(2);
Ydim = image.hdr.dime.pixdim(3);
Zdim = image.hdr.dime.pixdim(4);

%Generate I, J, K values

IJK(:,1) = round((X-Xorg)/Xdim);
IJK(:,2) = round((Y-Yorg)/Ydim);
IJK(:,3) = round((Z-Zorg)/Zdim);

IJK(:,4) = X;
IJK(:,5) = Y;
IJK(:,6) = Z;

IJKcoord.hdr.dime.dim(2) = length(IJK(:,1));
IJKcoord.hdr.dime.dim(3) = length(IJK(1,:));
IJKcoord.img = int32(IJK);
%niigzsave(IJKcoord,IJKname);

save(IJKname,'IJK');

end

