function draw_MagnitudeNodesWeights(method, bool_outlier, fig_number)
% draws the absolute values of the Nodes and Weights of a method
%
% if bool_outlier is true, plots outlier

if ~exist('bool_outlier','var')
    bool_outlier = true;
end

if ~exist('fig_number','var')
    fig_number = 32;
end

if fig_number == 0
    % create new figure
    figure;
    fig_number = get(gcf,'Number');
else
    figure(fig_number)
    clf;
end

absw = abs(method.w);
absbeta = abs(method.beta);

% sort ascending. 1 is smallest, n is biggest
[absw_sort, absw_indx] = sort(absw,'ascend');
absbeta_sort = sort(absbeta,'ascend');
%absw_indx = fliplr(absw_indx)
absw_sort(1:end-1);

if length(absw) > 1
    max_w = absw_sort(end-1);
    min_w = absw_sort(1);
    max_beta = absbeta_sort(end-1);
    min_beta = absbeta_sort(1);
else
    max_w = absw_sort(end);
    max_beta = absbeta_sort(end);
    min_w = absw_sort(1);
    min_beta = absbeta_sort(1);
end


%figure; 
tiledlayout(2,1); 
nexttile; 
semilogy(1:method.n, absw_sort,'bo-'); 
xlabel('n','Interpreter','latex')
ylabel('Weights $w$','Interpreter','latex')
title(sprintf('Total nodes: %d',method.n))

% if not bool_outlier, turn off the biggest value
if ~bool_outlier
    ylim([double(min_w)/100, double(max_w)*100]);
end

nexttile; 
semilogy(1:method.n, absbeta(absw_indx),'rx-');
ylabel('Nodes $\beta$','Interpreter','latex')
xlabel('n','Interpreter','latex')

% if not bool_outlier, turn off the biggest value
if ~bool_outlier
    ylim([double(min_beta)/2, double(max_beta)*2]);
end


end
