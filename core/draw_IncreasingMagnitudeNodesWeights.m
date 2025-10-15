function draw_IncreasingMagnitudeNodesWeights(method,bool_outlier, fig_number,manual_pause)
% draw the absolute values of Nodes and Weights for a struct-vector of methods, as n increases.
%
% Method is a struct, with important entries
% method.n  ---- the number of nodes
% method.w  ---- the weights
% method.beta -- the nodes
%
% bool_outlier, if false, does not plot the biggest value of w
% 
% fig_number is the output figure. Standard value is 32
%
% manual_pause, if true, wait for user input before updating each n


if ~exist('manual_pause','var')
    manual_pause = true;
end

if ~exist('fig_number','var')
    fig_number = 32;
end

% for AAA method
if ~exist('bool_outlier','var')
    bool_outlier = true;    % if true plot the outlier 
end

if fig_number == 0
    % create new figure
    figure;
    fig_number = get(gcf,'Number');
else
    figure(fig_number)
    clf;
end

for k=1:length(method); 
    draw_MagnitudeNodesWeights(method(k), bool_outlier,fig_number); 
    if manual_pause
        pause; 
    else
        pause(0.5);
    end

end


