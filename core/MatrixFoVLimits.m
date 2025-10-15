function limits = MatrixFoVLimits(A)
% compute the rectangle that contains the FoV of a matrix
% 
% limits is a (4,1) vector
% limits = [xmin, xmax, ymin, ymax]
%
% using lambda_max and lambda_min of (A+A')/2 and (A-A')/2i

Areal = (A+A')/2;
Aimag = (A-A')/(2*1i);

xmax = eigs(Areal,1,'largestreal');
xmin = eigs(Areal,1,'smallestreal');
ymax = eigs(Aimag,1,'largestreal');
%ymin = eigs(Aimag,1,'smallestreal');
ymin = -ymax;
% if A is real, then ymin = -ymax;

limits = [xmin, xmax, ymin, ymax];

end


