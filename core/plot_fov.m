function plot_fov(Q, d)
% plot the fov / numerical range of Q, together with some bounds valid for
% generators.
% Q may be a matrix, or 'random' (random generator), or 'worst' (worst-case
% generator)

if not(exist('d', 'var'))
    d = 5;
end
if strcmp(Q, 'random')
    Q = rand(d); Q = Q - diag(sum(Q,2));
    Q = Q / max(abs(diag(Q))); % normalize lambda = 1
elseif strcmp(Q, 'worst')
    Q = zeros(d);
    Q(2:end,1) = 1; Q = Q - diag(sum(Q,2));
elseif ismatrix(Q)
    d = length(Q);
else
    error('Wrong matrix specified');
end
ev = eig(Q);
lambda = max(abs(diag(Q)));
[rerange, imrange] = nrange(Q);
clf;
fill(rerange, imrange, 'cyan', 'faceAlpha', 0.3);
hold on;
plot(real(ev), imag(ev), 'or', 'MarkerFaceColor', 'red');
theta = linspace(0,2,100);
plot(-lambda + sqrt(length(Q))*lambda*cospi(theta), sqrt(length(Q))*lambda*sinpi(theta));
assert(d >= 5); % for the next formulas
xmin = -lambda*(1+sqrt(d+2)/2); xmax = lambda/2*(sqrt(d)-1);
ymin = -lambda*sqrt(2)/4*sqrt(d+sqrt(d^2-4*d+12));
ymax = -ymin;
rectangle('Position', [xmin ymin xmax-xmin ymax-ymin]);