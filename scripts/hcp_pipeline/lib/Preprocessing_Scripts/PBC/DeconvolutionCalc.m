function [ output_args ] = DeconvolutionCalc(T1wInput,T2wInput,Iterations,T1wKernelOutput,T2wKernelOutput)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

T1w = read_avw(T1wInput);
INITPSF = ones(9,9,9);
for i=1:Iterations
    [J,PSF] = deconvblind(T1w,INITPSF,10);
    INITPSF = PSF;
end

save(T1wKernelOutput,'PSF');

T2w = read_avw(T2wInput);
INITPSF = ones(9,9,9);
for i=1:Iterations
    [J,PSF] = deconvblind(T2w,INITPSF,10);
    INITPSF = PSF;
end

save(T2wKernelOutput,'PSF');

end

