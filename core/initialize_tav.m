%initialize_tav
% script for initializing the global variable tav
% which contains the correspendence indices-names-data for Abate-Whitt
% methods.

global tav; %important line

% table of methods
tav = cell(6,5);
% 1 - Name for displaying
% 2 - Name for passing to functions
% 3 - Colour of the plot
% 4 - Marker symbol
% 5 - MarkerSize

color_cyan = [0, 256, 256] / 256; % for Euler
color_green = [0, 256, 0] / 256; % for Gaver-Stehfest
color_blue = [0, 0, 256] / 256; % for Talbot
color_bordeaux = [180,54,25]/256; % for CME
color_orange = [247, 121, 10]/256; % for Zakian-Pade
color_ross = [250, 22, 72]/256; % for AAAME

%%%color_sea = [58, 252, 227]/256; % for weighted Euler
%color_sea = [6, 162, 201]/256; % for weighted Euler
% color_cyan = [0, 180, 256] / 256; % for Euler, different shade
% color_green = [0, 200, 0] / 256; % for Gaver, different shade


% new ordering
% First, the 3 classic methods, of blue-green colour, and hollow symbol
% then the CME method, a bordeaux dot; the Zakian-Padé rediscovery, an
% orange cross. 
% In the end, the new AAAME method, a red asterisk
tav{1,1} = 'Euler'; 
tav{1,2} = 'euler';
tav{1,3} = color_cyan;
tav{1,4} = '<';
tav{1,5} = 6;

tav{2,1} = 'Gaver-Stehfest'; 
tav{2,2} = 'gaver';
tav{2,3} = color_green;
tav{2,4} = 'd';
tav{2,5} = 6;

tav{3,1} = 'Talbot'; 
tav{3,2} = 'talbot';
tav{3,3} = color_blue;
tav{3,4} = 'o'; 
tav{3,5} = 6;

tav{4,1} = 'CME';
tav{4,2} = 'cme';
tav{4,3} = color_bordeaux;
tav{4,4} = '.';
tav{4,5} = 12;

tav{5,1} = 'Zakian-Pade'; 
tav{5,2} = 'zakian';
tav{5,3} = color_orange;
tav{5,4} = 'x';
tav{5,5} = 8;

tav{6,1} = 'TAME'; 
tav{6,2} = 'tame';
tav{6,3} = color_ross;
tav{6,4} = '*';
tav{6,5} = 6;


%{
tav{3,1} = 'Euler parametric'; 
tav{3,2} = 'euler4';
tav{3,3} = color_sea;
tav{3,4} = '>';
tav{3,5} = 6;
%}
