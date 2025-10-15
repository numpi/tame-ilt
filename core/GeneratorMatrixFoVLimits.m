function limits = GeneratorMatrixFoVLimits(d,lambda)
% compute the rectangle that contains the FoV of a d x d Generator
% 
% d is the size of the matrix
% lambda is the uniformization rate
%
% limits is a (4,1) vector
% limits = [xmin, xmax, ymin, ymax]
%
% according to bound in [Gau Wang Wu 2016]

xmin = (-1-sqrt(d+2)/2)*lambda;
xmax = (sqrt(d)-1)/2*lambda;
if d == 1
    warning('d must be larger than 1')
elseif d == 2
    ymax =  lambda/2;
elseif d == 3
    ymax =  sqrt(3)/2*lambda;
elseif d == 4
    ymax =  lambda;
else 
    ymax = sqrt(2*(d+sqrt(d^2-4*d+12)))/4*lambda;
end
ymin = -ymax; % they're complex conjugates
    

limits = [xmin, xmax, ymin, ymax];

end


