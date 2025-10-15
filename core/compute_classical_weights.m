nmax = 100;
dig = 100;
bool_vpa = true;
bool_verbose = true;

if bool_verbose
    fprintf('Start compute_classical_weights.m script. bool_vpa = %d\n',bool_vpa)
end


if bool_verbose
    fprintf('  euler n=')
end
euler = ILTweights(3,'euler'); % initialize it as empty struct
euler(1) = []; 
for n = 3:2:nmax
    euler(end+1) = ILTweights(n, 'euler', bool_vpa, dig);
    if bool_verbose
        fprintf(' %d',n)
    end
end
filename = sprintf('euler_%ddigits.mat', dig);
save(filename, 'euler');
euler_double = convert_to_double(euler);
save('euler_double.mat', 'euler_double');
if bool_verbose
    fprintf('. Done\n')
end

if bool_verbose
    fprintf('  gaver n=')
end
gaver = ILTweights(2,'gaver'); % initialize it as empty struct
gaver(1) = [];
for n = 2:2:nmax
    gaver(end+1) = ILTweights(n, 'gaver', bool_vpa, dig);
    if bool_verbose
        fprintf(' %d',n)
    end
end
filename = sprintf('gaver_%ddigits.mat', dig);
save(filename, 'gaver');
gaver_double = convert_to_double(gaver);
save('gaver_double.mat', 'gaver_double');
if bool_verbose
    fprintf('. Done\n')
end

if bool_verbose
    fprintf('  talbot n=')
end
talbot = ILTweights(3,'talbot'); % initialize it as empty struct
talbot(1) = [];
for n = 1:nmax
    talbot(end+1) = ILTweights(n, 'talbot', bool_vpa, dig);
    if bool_verbose
        fprintf(' %d',n)
    end
end
filename = sprintf('talbot_%ddigits.mat', dig);
save(filename, 'talbot');
talbot_double = convert_to_double(talbot);
save('talbot_double.mat', 'talbot_double');
if bool_verbose
    fprintf('. Done\n')
end

if bool_verbose
    fprintf('  cme n=')
end
cme = ILTweights(2,'cme'); % initialize it as empty struct
cme(1) = [];
for n = 2:nmax
    cme(end+1) = ILTweights(n, 'cme', bool_vpa, dig);
    if bool_verbose
        fprintf(' %d',n)
    end
end
filename = sprintf('cme_%ddigits.mat', dig);
save(filename, 'cme');
cme_double = convert_to_double(cme);
save('cme_double.mat', 'cme_double');
if bool_verbose
    fprintf('. Done\n')
end

if bool_verbose
    fprintf('  zakian n=')
end
zakian = ILTweights(2,'zakian'); % initialize it as empty struct
zakian(1) = [];
for n = 1:nmax
    zakian(end+1) = ILTweights(n, 'zakian', bool_vpa, dig);
    if bool_verbose
        fprintf(' %d',n)
    end
end
filename = sprintf('zakian_%ddigits.mat', dig);
save(filename, 'zakian');
zakian_double = cleanup_conjugates(convert_to_double(zakian));
save('zakian_double.mat', 'zakian_double');
if bool_verbose
    fprintf('. Done\n')
end

