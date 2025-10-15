function [yy, ee, n] = ErrorOfILT(Y1,Lf,t,method,whichnorm)
% Calculate ILT and error. 
%
% Input:
%    Y1         true value of f in point t
%    Lf         handle to the Laplace transform
%    t          time instant. Assumed to be a scalar
%    method     is an array of structs of the Abate-Whitt method
%    whichnorm  error norm to use for matrix valued functions
%
% the function Lf and the values Y1 (which are f(t)) can be either scalar
% or matricial
%
% Output: three variable of length equal to length(method)
%    yy    cell of computed solutions (should be similar to Y1) 
%    ee    vector of errors, ee(j) = norm(yy{j}-Y1)
%    n     vector of the order of methods, n(j) = method(j).n
%
% Dependencies. ErrorOfILT:
% - is used in script_Experiment*.mlx
% - uses function ilt

bool_verbose = true;
lun = length(method);

yy=cell(lun,1);
ee=zeros(lun,1);
n=zeros(lun,1);

if ~exist('whichnorm','var')
    whichnorm = 'inf';
end
%whichnorm is either 'inf' or 2

for ii=1:length(method)
    yy{ii} = ilt(Lf,t,method(ii));
    % use infinity norm, which is max row sum
    ee(ii) = double(norm(Y1 - yy{ii},whichnorm)); 
    %ee(ii) = max(abs(double(Y1 - yy{ii})),[],'all'); % try error in max infinity norm

    n(ii) = method(ii).n; 
    
    if bool_verbose
        fprintf('%d ',n(ii)); % standard verbosity
        %fprintf('%d %d \n',ii, n(ii)); % for debug
    end   
end
if bool_verbose
    fprintf('\n')
end

end