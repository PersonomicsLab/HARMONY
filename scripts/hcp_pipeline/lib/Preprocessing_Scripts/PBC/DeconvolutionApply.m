function [ output_args ] = DeconvolutionApply(T1wInput,T2wInput,T1wOutput,T2wOutput,T1wKernelInput,T2wKernelInput)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

T1w = read_avw(T1wInput);
load(T1wKernelInput);
J = deconvlucy(T1w, kernel);
save_avw(J,T1wOutput,'f',[0.8 0.8 0.8 1]);

T2w = read_avw(T2wInput);
load(T2wKernelInput);
J = deconvlucy(T2w, kernel);
save_avw(J,T2wOutput,'f',[0.8 0.8 0.8 1]);

end

