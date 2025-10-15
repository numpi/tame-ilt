function draw_NodesWeights(method, bool_aaa_outlier, mtd_number, fig_number)
% Draws the nodes and weights of a given Abate-Whitt method
% 
% method is a struct containing
% -- method.n the number of nodes
% -- method.w the weights
% -- method.beta the nodes 
% w and beta are row vectors of size num_nodi x 1
%
% mtd_number is the index of the method, according to global variable tav
% for Colour, FontSize, MarkerSize, Marker Shape
%
% draws a 2-tiled image, in figure(fig_number). 


% TODO: refactor usage of bool_aaa_outlier, and double image plot


%%%%%% initialize cell tav, with metadata of Abate-Whitt methods
%%{
initialize_tav;
global tav;

%kk_max = size(tav,1); % total number of Abate-Whitt methods
%}

bool_duplicate_beta = false; % to plot also conjugates 
bool_TwoImages = false;      % if true, plot figures 29 and 30,
                             % if false, plot one tiled figure 28

if ~exist('mtd_number','var')
    mtd_number = 6;
end

if ~exist('fig_number','var')
    fig_number = 0;
end

% for AAA method
if ~exist('bool_aaa_outlier','var')
    bool_aaa_outlier = true;    % if true plot the outlier 
end


%%%%% Weights and Nodes

% if statement for new figure
if fig_number == 0
    figure;
    fig_number = get(gcf,'Number');
else
    figure(fig_number)
    clf;
end

% if statement for one or two figures
if ~bool_TwoImages
    tiledlayout(1,2);
    nexttile
end

hold on
yline(0,'--','Color',0.3*[1,1,1],'HandleVisibility','off');
xline(0,'--','Color',0.3*[1,1,1],'HandleVisibility','off');
title(sprintf('Weights $w_n$ in the complex plane. N = %d', method.n),'Interpreter','latex','FontSize',16)

if isfloat(method.w)
    w_plot = complex(method.w);
else
    w_plot = complex(double(method.w));    
    %w_plot = method.w+1i*0; %% to look, doesn't work well anymore
end

if isequal(tav{mtd_number,2},'aaa') && ~bool_aaa_outlier
    % eliminate outlier of aaa
    [~, pos1] = max(abs(w_plot));
    w_plot(pos1) = [];
    if bool_aaa_outlier
        title(sprintf('Weights $w_n$ in the complex plane. N = %d', method.n),'Interpreter','latex','FontSize',16)
    else
        title(sprintf('Weights $w_n$ in the complex plane, without outlier. N = %d', method.n),'Interpreter','latex','FontSize',16)
    end    
end

plot(w_plot,'Color',tav{mtd_number,3},'Marker',tav{mtd_number,4},...
    'MarkerSize',tav{mtd_number,5}+3,'LineStyle','none','DisplayName', tav{mtd_number,1})


% if statement for one or two figures
if bool_TwoImages
    figure(fig_number+1)
    clf;
else
    nexttile
end

hold on
yline(0,'--','Color',0.3*[1,1,1],'HandleVisibility','off');
xline(0,'--','Color',0.3*[1,1,1],'HandleVisibility','off');
title(sprintf('Nodes $\\beta_n$ in the complex plane. N = %d', method.n),'Interpreter','latex','FontSize',16)


if isfloat(method.beta)
    b_plot = complex(method.beta);
else
    b_plot = complex(double(method.beta));    
    %b_plot = method.beta+1i*0; %% to look, doesn't work well anymore
end
if bool_duplicate_beta
    b_plot = [b_plot, conj(b_plot)];
end
if isequal(tav{mtd_number,2},'aaa') && ~bool_aaa_outlier
    % eliminate outlier of aaa
    [~, pos2] = max(abs(b_plot));
    b_plot(pos2) = [];
    if bool_aaa_outlier
        title(sprintf('Nodes $\\beta_n$ in the complex plane. N = %d', method.n),'Interpreter','latex','FontSize',16)
    else        
        title(sprintf('Nodes $\\beta_n$ in the complex plane, without outlier. N = %d', method.n),'Interpreter','latex','FontSize',16)
    end    
end
plot(b_plot,'Color',tav{mtd_number,3},'Marker',tav{mtd_number,4},...
    'MarkerSize',tav{mtd_number,5}+3,'LineStyle','none','DisplayName', tav{mtd_number,1})



if bool_TwoImages
    set(figure(fig_number),'Position',[0 300 500 400])
    set(figure(fig_number+1),'Position',[500 300 500 400])    
else
    set(figure(fig_number),'Position',[0 300 1000 400])
end


end




