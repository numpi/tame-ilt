function draw_Talbot_curve(alpha, r, maxth)
% Draw the integration contour of Talbot method
%
% the angle th varies in [-pi, pi]
% the contour is parametrized by
% z(th) = r * (2th / (1-e^(-2th)) + alpha*th)
%       = r * th * (sin(2th)/(1-cos(2th) + i*(alpha+1))
%
% r is the radius, alpha the vertical span
% maxth should be < 1
% 
% The contour has two horizontal asymptotes to -infinity 
% at height y = 2*pi*r*(alpha+1)
%


% standard values for variables
if ~exist('r','var')
    r = 1;
end
if ~exist('alpha','var')
    alpha = 1;
end
if ~exist('maxth','var')
    maxth = 0.9; 
end

upp_bound = maxth*pi;
% upper bound for the parameter theta of the parametrization
% it cannot be greater than 1*pi
% with 0.9*pi gives [xmin xmax] = [-9, 1] approximatively

th =  1i*linspace(-upp_bound,upp_bound,100);

Stt = r * (2*th ./ (1-exp(-2*th))+ alpha * th);

xmin = min(real(Stt));
xmax = max(real(Stt));
ymin = min(imag(Stt));
ymax = max(imag(Stt));

%fig1 = figure
clf
hold on
yline(0,'--','Color',0.3*[1,1,1],'HandleVisibility','off');
xline(0,'--','Color',0.3*[1,1,1],'HandleVisibility','off');
plot(Stt,'b-','LineWidth',1.3)
hold off
%xlim([-9, xmax+1])
%xlim([xmin, xmax])
xlim([xmin, xmax+min([xmax-xmin]/10,5)])

title(sprintf('Talbot contour with $r=%d$, $a=%d$',r, alpha),'Interpreter','latex','FontSize',16)

%set(fig1,'Position',[000 500 1200 300])
