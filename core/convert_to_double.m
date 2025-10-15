function sa = convert_to_double(sa)
% converts field w and beta from a structarray to double, and cleans up
% conjugates
for i = 1:length(sa)
    sa(i).w = double(sa(i).w);
    sa(i).beta = double(sa(i).beta);
end
