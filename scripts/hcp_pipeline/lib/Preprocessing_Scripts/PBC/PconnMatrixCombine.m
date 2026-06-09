function [ output_args ] = PconnMatrixCombine(PCONNOne,PCONNTwo,PCONNOutName,wbcommand)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here

PCONNOne=ciftiopen(PCONNOne,wbcommand);
PCONNTwo=ciftiopen(PCONNTwo,wbcommand);

PCONNOut=PCONNOne;
PCONNOut.cdata=single(zeros(size(PCONNOut.cdata,1),size(PCONNOut.cdata,2)));
PCONNOut.cdata(tril(ones(size(PCONNOut.cdata,1),size(PCONNOut.cdata,2)))==1)=PCONNOne.cdata(tril(ones(size(PCONNOut.cdata,1),size(PCONNOut.cdata,2)))==1);
PCONNOut.cdata(triu(ones(size(PCONNOut.cdata,1),size(PCONNOut.cdata,2)))==1)=PCONNTwo.cdata(triu(ones(size(PCONNOut.cdata,1),size(PCONNOut.cdata,2)))==1);

ciftisave(PCONNOut,PCONNOutName,wbcommand);
end

