function draw_IncreasingNodesWeights(method,bool_aaa_outlier, mtd_number, fig_number,manual_pause)
% draw Nodes and Weights for a struct-vector of methods, as n increases.
%
% Method is a struct, with important entries
% method.n  ---- the number of nodes
% method.w  ---- the weights
% method.beta -- the nodes
%
% bool_aaa_outlier, if false, does not plot the biggest value of beta nor w
% 
% fig_number is the output figure. Standard value is 30
%
% manual_pause, if true, wait for user input before updating each n


if ~exist('manual_pause','var')
    manual_pause = true;
end

if ~exist('fig_number','var')
    fig_number = 30;
end

if ~exist('mtd_number','var')
    mtd_number = 6;
end

% for AAA method
if ~exist('bool_aaa_outlier','var')
    bool_aaa_outlier = true;    % if true plot the outlier 
end

if fig_number == 0
    % create new figure
    figure;
    fig_number = get(gcf,'Number');
else
    figure(fig_number)
    clf;
end

for k=1:length(method)
    draw_NodesWeights(method(k), bool_aaa_outlier, mtd_number,fig_number); 
    if manual_pause
        pause; 
    else
        pause(0.5);
    end

end


