function plotdata = expapprox(method, limits, N, Zdomain)
% Plots the approximation error of exp(z)
%
% plotdata = expapprox(method, limits, N)
%
% w, beta are given weights and nodes.
%
% 
% "limits" can be [xmin xmax ymin ymax] or lambda, for the ball B(-lambda,lambda).
% if either lambda or (beta and w) are in vpa, all computations are done in vpa.
% N is the number of sample intervals (the x and y range in limits are divided
% into N intervals and N+1 points)
%
% Zdomain is to (optionally) draw the given domain Z

if not(exist('N', 'var'))
    N = 100; % number of discretization intervals
end
plot_circle = false;
if isscalar(limits)
    lambda = limits;
    limits = [-2*lambda 0 -lambda lambda];
    plot_circle = true;
end
if exist('Zdomain','var')
    plot_Z = true;
else
    plot_Z = false;
end

x = linspace(limits(1), limits(2), N+1);
%x = linspace(-lambda, lambda, N+1);
y = linspace(limits(3), limits(4), N+1);
[X, Y] = meshgrid(x, y);
Z = X + 1i*Y;

expZ = exp(Z);
R = zeros(size(Z), 'like', Z);
for i = 1:length(method.w)
    R = R + method.w(i) ./ (method.beta(i)-Z);
    R = R + method.w(i)' ./ (method.beta(i)'-Z); % include conjugate weights explicitly
end
R = R/2;
err = double(abs(expZ - R));
logerr = log10(err);
imagesc(double(x), double(y), logerr, [-16, 0]); colorbar();

if plot_circle
    t = linspace(-1, 1, 301);
    line(-lambda + lambda*cospi(t), lambda*sinpi(t), 'Color', 'black');
end
hold on;
if plot_Z
    plot(Zdomain, 'Color', 'black','Marker','x');
end

poles = method.beta;
poles = poles(abs(method.w) > 1e-14); % removes spurious poles for a nicer plot
poles = unique([poles(:); conj(poles(:))]);
plot(real(poles), imag(poles), 'or');
hold off;

plotdata = [X(:), Y(:), logerr(:)];
