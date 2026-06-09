function [IDX] = kmeans_batch(varargin)
%Perform kmeans on input matrix and generate label volume to view results

if nargin<1
    inpt_mat = load('/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/sfdt_matrix2_3mmROIs_rho');
else
    inpt_mat = load(varargin{1});
end

if nargin<2
    centers = load('
else
    clusters = varargin{2};
end

if nargin<3
    baseimage = niigzopen('/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/PC_Subject13');
else           
    baseimage = niigzopen(varargin{3});
end

if nargin<4
    coords = load('/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/newROI_mask_intersect_coords_3mm_mat2');
else
    coords  = load(varargin{4});
end

if nargin<5
    imagename =  ['/media/1TB/Pittsburgh_Competition/Subject1/ForFreeSurfer/Results/L_FreeSurferWhiteMatterSurface3_Results_pd/kmeans_' num2str(clusters) '_sfdt_matrix2_3mmROIs_rho'];
else
    imagename = varargin{5};
end

input_matrix = inpt_mat.squareROI_matrix;
[IDX, C] = kmeans(input_matrix,clusters);

image = baseimage;
image.img = zeros(size(image.img));

X = coords.SOIs(:,1);
Y = coords.SOIs(:,2);
Z = coords.SOIs(:,3);


for n=1:length(IDX)
    image.img(X(n)+1,Y(n)+1,Z(n)+1) = IDX(n);
end


niigzsave(image,imagename);