function [ output_args ] = PhysioProc(PhysioIn,PhysioRawIn,PhysioOut,PhysioMaskOut,PhysioHpOut,PhysioRawOut,PhysioMaskRawOut,Offset,hp,TR,pTR,ntps,MVMIn,MVMOut)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
evs=14; %Hardcode for now
raw=2; %Hardcode for now
pntps=round((ntps*TR)/pTR);
disp(pntps);
disp(exist(PhysioIn,'file'));
if exist(PhysioIn,'file') == 2
    Physio=demean(load(PhysioIn));
    if size(Physio,2) == evs       
        PhysioRaw=load(PhysioRawIn);
        if ~(length(Physio) == ntps)
            PhysioMask=[single(ones(length(Physio),1)) single(zeros(ntps-length(Physio),1))];
            Physio(length(Physio)+1:ntps,:)=0;
            PhysioRaw(length(PhysioRaw)+1:pntps,1)=[PhysioRaw(end:1)+pTR:pTR:(pntps/pTR)-pTR];
            PhysioRaw(length(Physio)+1:pntps,2)=0;
            PhysioMaskRaw=[single(ones(length(PhysioRaw),1)) single(zeros(pntps-length(PhysioRaw),1))];
        else
            PhysioMask=single(ones(length(Physio),1));
            PhysioMaskRaw=single(ones(length(PhysioRaw),1));
        end
        PhysioRaw(:,1)=PhysioRaw(:,1)+(Offset*TR);
        PhysioRaw(:,2)=demean(PhysioRaw(:,2));

        if hp==0
            Physio=detrend(Physio);
            save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioOut,'f',[1 1 1 TR]);
        end
        if hp>0
            save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioOut,'f',[1 1 1 TR]);
            call_fsl(sprintf(['fslmaths ' PhysioOut ' -bptf %f -1 ' PhysioHpOut],0.5*hp/TR));
        else
            save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioOut,'f',[1 1 1 TR]);
        end
        save_avw(reshape(PhysioMask',size(PhysioMask,2),1,1,size(PhysioMask,1)),PhysioMaskOut,'f',[1 1 1 TR]);
        dlmwrite(PhysioRawOut,PhysioRaw,'\t');
        dlmwrite(PhysioMaskRawOut,PhysioMaskRaw,'\t');
     else
        Physio=single(zeros(ntps,evs));
        PhysioMask=single(zeros(ntps,1));
        PhysioRaw=single(zeros(pntps,raw));
        PhysioMaskRaw=single(zeros(pntps,1));
        save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioOut,'f',[1 1 1 TR]);
        save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioHpOut,'f',[1 1 1 TR]);
        save_avw(reshape(PhysioMask',size(PhysioMask,2),1,1,size(PhysioMask,1)),PhysioMaskOut,'f',[1 1 1 TR]);
        dlmwrite(PhysioRawOut,PhysioRaw,'\t');
        dlmwrite(PhysioMaskRawOut,PhysioMaskRaw,'\t');
     end
else
    Physio=single(zeros(ntps,evs));
    PhysioMask=single(zeros(ntps,1));
    PhysioRaw=single(zeros(pntps,raw));
    PhysioMaskRaw=single(zeros(pntps,1));
    save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioOut,'f',[1 1 1 TR]);
    save_avw(reshape(Physio',size(Physio,2),1,1,size(Physio,1)),PhysioHpOut,'f',[1 1 1 TR]);
    save_avw(reshape(PhysioMask',size(PhysioMask,2),1,1,size(PhysioMask,1)),PhysioMaskOut,'f',[1 1 1 TR]);
    dlmwrite(PhysioRawOut,PhysioRaw,'\t');
    dlmwrite(PhysioMaskRawOut,PhysioMaskRaw,'\t');
end

MVM=demean(load(MVMIn));
dlmwrite(MVMOut,MVM,'\t');

end

