% script to compute nodes and weights for the aaa method in double precision

nmax = 100;
%dig = 100;
%bool_vpa = false;
bool_verbose = true;

if bool_verbose
    fprintf('Start compute_tame_double_weights.m script. bool_vpa = %d\n',bool_vpa)
end

% the domain Z is a circle B(-r,r)
r = 1;

if bool_verbose
    fprintf('  tame n=')
end
tame_double = AAAweights(2); % just to initialize the struct
tame_double(1) = [];
for n = [1:1:12, 14:2:nmax] 
    tame_double(end+1) = AAAweights(n,'bool_vpa',false,'Zshape','circle','r',r);
    % you can choose other shapes of Z; see AAAweights documentation
    if bool_verbose
        fprintf(' %d',n)
    end
end
tame_double = remove_duplicated_n(cleanup_conjugates(tame_double));
filename = sprintf('tame_double_r%g.mat', r);
save(filename, 'tame_double');
if bool_verbose
    fprintf('. Done\n')
end
