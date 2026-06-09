function [] = SplitDWIsAndB0s(dir,datafile)
    Diffusion = niigzopen([dir '/' datafile]);
    bvecs = load([dir '/bvecs']);
    bvals = load([dir '/bvals']);
    DWICount = 0;
    BOCount = 0;

    for i=1:size(Diffusion.img,4)
        if bvals(1,i) > 0
            DWICount = DWICount + 1;
        else
            BOCount = BOCount + 1;
        end
    end
    DWIs = Diffusion;
    DWIs.img = zeros(size(DWIs.img,1),size(DWIs.img,2),size(DWIs.img,3),DWICount);
    BOs = DWIs;
    BOs.img = zeros(size(BOs.img,1),size(BOs.img,2),size(BOs.img,3),BOCount);
    DWICount = 0;
    BOCount = 0;
 
    for i=1:size(Diffusion.img,4)
        if bvals(1,i) > 0
            DWICount = DWICount + 1;
            DWIs.img(:,:,:,DWICount) = Diffusion.img(:,:,:,i);
        else
            BOCount = BOCount + 1;
            BOs.img(:,:,:,BOCount) = Diffusion.img(:,:,:,i);
        end
    end
    DWIs.hdr.dime.dim(1,5) = DWICount;
    BOs.hdr.dime.dim(1,5) = BOCount;
    niigzsave(DWIs,[dir '/' datafile '_DWIs'])
    niigzsave(BOs,[dir '/' datafile '_BOs'])
end