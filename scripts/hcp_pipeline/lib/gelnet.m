function [P,C_eln] = gelnet(C,lambda,alpha)
% Estimates a sparse precision matrix using an elastic net type penalty.
% Inputs: 
%   C: sample covariance matrix
%     lambda: Penalization parameter, non-negative scalar (default = 0.1)
%     alpha: Elastic net tuning parameter, scalar between [0 and 1],
%            0 corresponds to ridge (L2) type penalty and 1 corresponds to lasso (L1)
%            type penalty. Values inbetween lead to elastic net type penalties.
%            (default = 0.5)
% Outputs:
%   P: estimated sparse precision matrix 
%   C_eln: estimated sparse convariance matrix
%
%
% This is a Matlab wrapper around the R function gelnet from package 
% GLassoElnetFast by Tobias Tuckstuhl
% https://github.com/TobiasRuckstuhl/GLassoElnetFast
% https://arxiv.org/pdf/2101.02148.pdf
%
% Notes: Data is passed between R and matlab with temporary files.
%        A warning is given if the algorithm does not converge.

% ToDo: 
%   Automatically tune lambda like glmnet does
%   handle more of gelnet's optional parameters, e.g. max # of iters
%   interface matlab and R without temporary files
%
% Burke Rosen 
% 2023-09-29

%% handle inputs
if nargin < 1 
  help gelnet
  return
end
if nargin < 2 || isempty(lambda)
  lambda = 0.1;
end
if nargin < 3 || isempty(alpha)
  alpha = 0.5;
end

%% save C as temporary .mat file
cFile = [tempname '.mat'];
save(cFile,'C','-v7.3');

%% write and execute R script
rFile = [tempname '.r'];
oFile = [tempname '.h5'];
fid = fopen(rFile,'w');
fprintf(fid,['library("rhdf5")\nlibrary("GLassoElnetFast")\n' ...
  'C <- h5read("%s", "C")\nobj <- gelnet(S=C,lambda=%f,alpha=%f)\n' ...
  'h5write(obj,file = "%s",name = "obj")'],cFile,lambda,alpha,oFile);
[stat,out] = system(['~/miniconda3/envs/elastic2/bin/Rscript ' rFile]);
if stat || ~exist(oFile,'file')
  delete(cFile);
  delete(rFile);
  error('R script failed.\n %s',out);
end

%% load R outputs
P = h5read(oFile,'/obj/Theta');
didConverge = h5read(oFile,'/obj/conv');
if ~didConverge
  warning('gelnet did not converge.');
end
if nargout > 1
  C_eln = h5read(oFile,'/obj/W');
end

%% clean up
delete(cFile);
delete(rFile);
delete(oFile);

end %EOF
