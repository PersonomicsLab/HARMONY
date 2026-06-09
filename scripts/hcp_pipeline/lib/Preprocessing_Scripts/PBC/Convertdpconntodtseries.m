function [ output_args ] = Convertdpconntodtseries(input,output,header,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

input = ciftiopen(input,wbcommand);
header = ciftiopen(header,wbcommand);

header.cdata = input.cdata;
ciftisave(header,output,wbcommand);

end

