function [ output_args ] = fMRI_TimeCourse_Converter(dir,subject)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
    %fmri = niigzopen([dir 'FromAlex/fcMRI_Preprocessed_Timecourse']);
    %mask = niigzopen([dir 'FromAlex/glm_atlas_mask_333']);
    T1 = niigzopen([dir '/FromAlex/vcp00_mpr_n1_333_t88']);
    ThreeMMSpace = niigzopen([dir '/ForFreeSurfer/' subject '3']);
    xOffset = 7;
    yOffset = 7; %Seems there is an additional 1 voxel offset beyond the original image?
    zOffset = 6;
    NewT1 = ThreeMMSpace;
    NewT1.img = zeros(size(NewT1.img,1),size(NewT1.img,2),size(NewT1.img,3));
    %for I=1:size(T1.img,1)
        %for J=1:size(T1.img,2)
            %for K=1:size(T1.img,2)
                %NewT1.img(I+xOffset,J+yOffset,K+zOffset)=T1.img(I,J,K);
            %end
        %end
    %end
    NewT1.img(xOffset:xOffset + size(T1.img,1)-1,yOffset:yOffset + size(T1.img,2)-2,zOffset:zOffset + size(T1.img,3)-1) = T1.img(:,1:size(T1.img,2)-1,:);
    niigzsave(NewT1,[dir '/FromAlex/vcp00_mpr_n1_333_t88_3']);
end

