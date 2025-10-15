function [pol, res, zer] = prz(zj, fj, wj)
%   Compute poles, residues, and zeros of rational fun in barycentric form.
%
% Adapted from the AAA code in Chebfun, original copyright notice:
%
% Copyright 2023 by The University of Oxford and The Chebfun Developers.
% See http://www.chebfun.org/ for Chebfun information.
%
% This version includes modifications by Deniskin and Poloni, 2025
% to make it compatible with VPA inputs and add parameter `zero_at_inf`

% Compute poles via generalized eigenvalue problem:
m = length(wj);
B = eye(m+1, 'like', wj);
B(1,1) = 0;
E = [0 wj.'; ones(m, 1) diag(zj)];

infpos = find(isinf(zj), 1); % deals with one pole being inf
if ~isempty(infpos)
    B(infpos+1, infpos+1) = 0;
    E(infpos+1, infpos+1) = -1;
end

if isa(zj,'sym')
    % work around the fact that there is no eig(A,B) in vpa
    pol = 1 ./ eig(E\B);
else
    pol = eig(E, B);
end


pol = pol(~isinf(pol));

% Compute residues via formula for res of quotient of analytic functions:
C = 1./(pol - zj.');
C(:, infpos) = 1; % takes care of infinities 
N = C * (fj.*wj);
C(:, infpos) = 0;
Ddiff = -(C.^2) * wj;
res = N ./ Ddiff;

% Compute zeros via generalized eigenvalue problem:
E = [0 (wj.*fj).'; ones(m, 1) diag(zj)];
if ~isempty(infpos)
    B(infpos+1, infpos+1) = 0;
    E(infpos+1, infpos+1) = -1;
end
if isa(zj,'sym')
    % work around the fact that there is no eig(A,B) in vpa
    zer = 1 ./ eig(E\B);
else
    zer = eig(E, B);
end
zer = zer(~isinf(zer));

end % End of PRZ.
