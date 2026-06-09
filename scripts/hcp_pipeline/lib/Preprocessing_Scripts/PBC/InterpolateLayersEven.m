function [ metric ] = InterpolateLayersEven(lwhite,lpial,rwhite,rpial,volume,lmask,rmask,loutput,routput,dtsoutput,numabove,numbelow,numbetween,intermediatesurfacesoutfolder,wbcommand)
%This function interpolates laminar values evenly distributed between and
%slightly beyond the white and pial surfaces.  It incorrectly assumes that
%cortical layers do not vary with gyrification

%It interpolates the value with trilinear interpolation

nii = niigzopenforceneuro(volume);

white = gifti(lwhite);

pial = gifti(lpial);

mask = gifti(lmask);

[metric intermediateSurfaces] = InterpolateLayersEvenInternal(white,pial,nii,mask,numabove,numbelow,numbetween);

save(gifti(metric'),loutput,'GZipBase64Binary')

for i=1:length(intermediateSurfaces)
    surf = white;
    surf.vertices = intermediateSurfaces{i};
    %%surf.vertices = intermediateSurfaces{i}';
    %%surf.faces = surf.faces';
    save(surf,[intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.surf.gii'],'GZipBase64Binary');
    %unix([wbcommand ' -volume-to-surface-mapping ' volume '.nii.gz ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.surf.gii ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.func.gii -trilinear']);
    %%unix(['caret_command -file-convert -sc -is GS ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.surf.gii -os CARET ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.coord.gii ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.topo.gii CLOSED FIDUCIAL']);
    %%unix(['caret_command -volume-map-to-surface ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.coord.gii ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.topo.gii ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.func.gii ' intermediatesurfacesoutfolder '/L.' num2str(i,'%02d') '.func.gii METRIC_INTERPOLATED_VOXEL ' volume '.nii.gz']);
end   

white = gifti(rwhite);

pial = gifti(rpial);

mask = gifti(rmask);

[metric intermediateSurfaces] = InterpolateLayersEvenInternal(white,pial,nii,mask,numabove,numbelow,numbetween);

save(gifti(metric'),routput,'GZipBase64Binary')

for i=1:length(intermediateSurfaces)
    surf = white;
    surf.vertices = intermediateSurfaces{i};
    %%surf.vertices = intermediateSurfaces{i}';
    %%surf.faces = surf.faces';
    save(surf,[intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.surf.gii'],'GZipBase64Binary');
    %unix([wbcommand ' -volume-to-surface-mapping ' volume '.nii.gz ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.surf.gii ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.func.gii -trilinear']);
    %%unix(['caret_command -file-convert -sc -is GS ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.surf.gii -os CARET ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.coord.gii ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.topo.gii CLOSED FIDUCIAL']);
    %%unix(['caret_command -volume-map-to-surface ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.coord.gii ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.topo.gii ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.func.gii ' intermediatesurfacesoutfolder '/R.' num2str(i,'%02d') '.func.gii METRIC_INTERPOLATED_VOXEL ' volume '.nii.gz']);
end   

unix(['caret_command -create-cifti-dense-timeseries -time-step ' num2str(1/(numbetween)) ' -cifti-structure-name CIFTI_STRUCTURE_CORTEX_LEFT -input-surface-roi ' lmask ' -input-timeseries ' loutput ' -cifti-structure-name CIFTI_STRUCTURE_CORTEX_RIGHT -input-surface-roi ' rmask ' -input-timeseries ' routput ' -output-cifti-file ' dtsoutput]);


end

function [metric intermediateSurfaces] = InterpolateLayersEvenInternal(white,pial,nii,mask,numabove,numbelow,numbetween)

white = white.vertices;

pial = pial.vertices;

tvals = [0-(numbelow*(1/numbetween)):1/(numbetween):1+(numabove*(1/numbetween))];

for i=1:length(tvals)
    i
    intermediateSurfaces{i}(:,1) = tvals(i).*(pial(:,1) - white(:,1)) + white(:,1);
    intermediateSurfaces{i}(:,2) = tvals(i).*(pial(:,2) - white(:,2)) + white(:,2);
    intermediateSurfaces{i}(:,3) = tvals(i).*(pial(:,3) - white(:,3)) + white(:,3);
end

for ii=1:length(intermediateSurfaces)
    ii
    x = intermediateSurfaces{ii}(:,1);
    y = intermediateSurfaces{ii}(:,2);
    z = intermediateSurfaces{ii}(:,3);
    
    iS=((x-nii.hdr.hist.srow_x(4))./nii.hdr.dime.pixdim(2))+1;
    jS=((y-nii.hdr.hist.srow_y(4))./nii.hdr.dime.pixdim(3))+1;
    kS=((z-nii.hdr.hist.srow_z(4))./nii.hdr.dime.pixdim(4))+1;
    
    i0=floor(iS);
    j0=floor(jS);
    k0=floor(kS);
    i1=ceil(iS);
    j1=ceil(jS);
    k1=ceil(kS);
    
    x0=((i0-1) .* nii.hdr.dime.pixdim(2)) + nii.hdr.hist.srow_x(4);
    y0=((j0-1) .* nii.hdr.dime.pixdim(3)) + nii.hdr.hist.srow_y(4);
    z0=((k0-1) .* nii.hdr.dime.pixdim(4)) + nii.hdr.hist.srow_z(4);
    x1=((i1-1) .* nii.hdr.dime.pixdim(2)) + nii.hdr.hist.srow_x(4);
    y1=((j1-1) .* nii.hdr.dime.pixdim(3)) + nii.hdr.hist.srow_y(4);
    z1=((k1-1) .* nii.hdr.dime.pixdim(4)) + nii.hdr.hist.srow_z(4);
    
    I1=nii.img(sub2ind(size(nii.img),i0,j0,k0)).*(abs(z1-z)./nii.hdr.dime.pixdim(4))+nii.img(sub2ind(size(nii.img),i0,j0,k1)).*(abs(z-z0)./nii.hdr.dime.pixdim(4));
    I2=nii.img(sub2ind(size(nii.img),i0,j1,k0)).*(abs(z1-z)./nii.hdr.dime.pixdim(4))+nii.img(sub2ind(size(nii.img),i0,j1,k1)).*(abs(z-z0)./nii.hdr.dime.pixdim(4));
    J1=nii.img(sub2ind(size(nii.img),i1,j0,k0)).*(abs(z1-z)./nii.hdr.dime.pixdim(4))+nii.img(sub2ind(size(nii.img),i1,j0,k1)).*(abs(z-z0)./nii.hdr.dime.pixdim(4));
    J2=nii.img(sub2ind(size(nii.img),i1,j1,k0)).*(abs(z1-z)./nii.hdr.dime.pixdim(4))+nii.img(sub2ind(size(nii.img),i1,j1,k1)).*(abs(z-z0)./nii.hdr.dime.pixdim(4));
    
    w1=I1.*(abs(y1-y)./nii.hdr.dime.pixdim(3))+I2.*(abs(y-y0)./nii.hdr.dime.pixdim(3));
    w2=J1.*(abs(y1-y)./nii.hdr.dime.pixdim(3))+J2.*(abs(y-y0)./nii.hdr.dime.pixdim(3));
    
    metric(:,ii) = w1.*(abs(x1-x)./nii.hdr.dime.pixdim(2))+w2.*(abs(x-x0)./nii.hdr.dime.pixdim(2));
end

metric(mask.cdata == 0,:) = 0; 

%metric = [metric mean(metric(:,2:10),2)];

%f = fspecial('gaussian',9,(5/2.3548));

%f = sum(f,2);

%metric = [metric (metric(:,2:10) * f)];

end