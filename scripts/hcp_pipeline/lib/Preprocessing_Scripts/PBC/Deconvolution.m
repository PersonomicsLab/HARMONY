function [ output_args ] = DeconvolutionApply(T1wInput,T2wInput,T1wOutput,T2wOutput,Iterations)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

T1w = read_avw(T1wInput);
INITPSF = ones(9,9,9);
for i=1:Iterations
    [J,PSF] = deconvblind(T1w,INITPSF,10);
    INITPSF = PSF;
end
save_avw(J,T1wOutput,'f',[0.8 0.8 0.8 1]);

T2w = read_avw(T2wInput);
INITPSF = ones(9,9,9);
for i=1:Iterations
    [J,PSF] = deconvblind(T2w,INITPSF,10);
    INITPSF = PSF;
end
save_avw(J,T2wOutput,'f',[0.8 0.8 0.8 1]);

end

