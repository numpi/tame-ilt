% Load precomputed weights for several methods in double precision
base_folder = fullfile(fileparts(mfilename('fullpath')), 'methods');

fprintf('Loading doubles: ')
load(fullfile(base_folder, "euler_double.mat")); fprintf('euler, ')
load(fullfile(base_folder, "gaver_double.mat")); fprintf('gaver, ')
load(fullfile(base_folder, "talbot_double.mat")); fprintf('talbot, ')
load(fullfile(base_folder, "zakian_double.mat")); fprintf('zakian, ')
load(fullfile(base_folder, "cme_double.mat")); fprintf('cme, ')
load(fullfile(base_folder, "tame_optimal.mat")); fprintf('tame_optimal.')
fprintf('\n')

%Optionally, load every method at the same time from AWmethods
%load(fullfile(base_folder, "AWmethods_double.mat")); fprintf('AWmethods, ')


%{
fprintf('Loading vpa:     ')
load("euler_100digits.mat"); fprintf('euler, ')
load("gaver_100digits.mat"); fprintf('gaver, ')
load("talbot_100digits.mat"); fprintf('talbot, ')
load("zakian_100digits.mat"); fprintf('zakian, ')
load("cme_100digits.mat"); fprintf('cme, ')
fprintf('\n')

%}