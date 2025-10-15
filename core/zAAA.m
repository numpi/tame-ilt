function Z = zAAA(shape,lambda, n, limits)
% generate a domain Z for AAA
%
% Z = zAAA(shape,lambda, n, limits)
%
% n is the number of points to use. Defaults to 1000
% 
% if shape == 'circle'
%   return n+1 equispaced points on the circle of radius lambda and 
%   center -lambda.
%   lambda defaults to 1
%   Used for Fluid Queues.
%
% if shape == 'line'
%   return n+1 points in [-lambda, 0] instead. 
%   lambda defaults to 30
%   Used for SE and LS functions
%
% if shape == 'vertical'
%   return n+1 points in [-i*lambda, i*lambda] instead. 
%   lambda defaults to 30
%   Used for functions with known Fourier series
%
% if shape == 'box' or 'rectangle'
%   Return 2n points on border of the rectangle with coordinates given 
%   by limits. 
%   Used for ME functions
% 
%
% lambda is the scale parameter,
%   

if not(exist('shape', 'var'))
    shape = 'circle';
end

if not(exist('lambda', 'var'))
    if strcmp(shape,'line') || strcmp(shape,'vertical')
        lambda = 30;
    else
        lambda = 1;
    end
end

if not(exist('n', 'var'))
    n = 1000;
end

if not(exist('limits', 'var'))
    limits = [-3 1 -1 1];
    %% limits is [x_min x_max y_min y_max];
end

if strcmpi(shape, 'line')
    Z = linspace(-lambda, 0, n+1);
elseif strcmpi(shape, 'vertical')
    Z = linspace(-lambda*1i, lambda*1i, n+1);
elseif strcmpi(shape, 'circle')
    % this formulation ensures exact zeros and conjugates
    t = linspace(-1, 1, n+1);
    Z = -lambda + lambda * (cospi(t) + 1i*sinpi(t)); % left half-plane
elseif (strcmpi(shape, 'box') || strcmpi(shape, 'rectangle'))
    xmin = limits(1);
    xmax = limits(2);
    ymin = limits(3);
    ymax = limits(4);
    if ymin > ymax
        warning('ymin = limits(3) is greater than ymax = limits(4)')
        y_temp = ymin;
        ymin = ymax;
        ymax = y_temp;
    end
    if xmin > xmax
        warning('xmin = limits(1) is greater than xmax = limits(2)')
        x_temp = xmin;
        xmin = xmax;
        xmax = x_temp;
    end
    
    % divide points proportionally to x and y side. 
    % Guarantee at least n/10 points to each side
    ny = floor(min(max((ymax-ymin)/(xmax-xmin+ymax-ymin),n/10),n*9/10));
    nx = n-ny;

    Zx = linspace(xmin,xmax,nx+1);
    Zy = linspace(ymin,ymax,ny+1);

    Z = [(1i*Zy(2:end-1)+xmax), (Zx(end:-1:1) + 1i*ymax), (1i*Zy(end-1:-1:2)+xmin), (Zx + 1i*ymin)];
else
    error('Invalid shape specified. Please choose from ''line'', ''vertical'', ''circle'', or ''box''.');
end

end
