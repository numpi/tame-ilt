% script to compute nodes and weights for the aaa method in vpa

nmax = 100;
dig = 100;
bool_vpa = true;
bool_verbose = true;

if bool_verbose
    fprintf('Start compute_tame_vpa_weights.m script. bool_vpa = %d\n',bool_vpa)
end

% the domain Z is a circle B(-r,r)
r = 1;

if bool_verbose
    fprintf('  tame n=')
end
tame_vpa = AAAweights(2); % just to initialize the struct
tame_vpa(1) = [];
for n = [1:1:12, 14:2:nmax] 
    tame_vpa(end+1) = AAAweights(n,'bool_vpa',bool_vpa,'dig',dig,'Zshape','circle','r',r);
    % you can choose other shapes of Z; see AAAweights documentation
    if bool_verbose
        fprintf(' %d',n)
    end
end
tame_vpa = remove_duplicated_n(cleanup_conjugates(tame_vpa));
filename = sprintf('tame_%ddigits_r%g.mat', dig, r);
save(filename, 'tame_vpa');
if bool_verbose
    fprintf('. Done\n')
end

% convert parameters obtained in vpa to double
% this is discouraged! It is better to compute parameters directly in double
tame_vpa2double = remove_duplicated_n(cleanup_conjugates(convert_to_double(tame_vpa)));
filename = sprintf('tame_vpa2double_r%g.mat', r);
save(filename, 'tame_vpa2double');
if bool_verbose
    fprintf('Converted to double.\n')
end

