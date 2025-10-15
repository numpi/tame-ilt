% Load precomputed weights for several methods in high precision (VPA)

base_folder = fullfile(fileparts(mfilename('fullpath')), 'methods');

fprintf('Loading vpa:     ')
load(fullfile(base_folder, "euler_100digits.mat")); fprintf('euler, ')
load(fullfile(base_folder, "gaver_100digits.mat")); fprintf('gaver, ')
load(fullfile(base_folder, "talbot_100digits.mat")); fprintf('talbot, ')
load(fullfile(base_folder, "zakian_100digits.mat")); fprintf('zakian, ')
load(fullfile(base_folder, "cme_100digits.mat")); fprintf('cme, ')
fprintf('\n')
