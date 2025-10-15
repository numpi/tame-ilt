function cleanmethod = remove_duplicated_n(method)
% remove excessive copies of methods that have the same order N
%
% cleanmethod = cleanup_conjugates(method)
%
% method should be a structarray.

% initialize as old method, to preserve other metadata of the struct

n_vec = vertcat(method.n);
error_vec = vertcat(method.error);
indices_to_keep = [];

%for k = 1:length(method)
for k = 1:length(method)
    current_n = method(k).n;
   
    % find all values of n in cleanmethod equal to current_n    
    indices = find(n_vec == current_n);
    % if there are at least two indices
    if length(indices) > 1
        % find the errors associated to the indices
        errors = [indices, vertcat(method(indices).error)];
        [~, pos_min] = min(errors(:,2)); % smallest error
        indices_to_keep = [indices_to_keep; indices(pos_min)];
    else
        indices_to_keep = [indices_to_keep; indices]; % indices has length 1
    end
end
indices_to_keep = unique(indices_to_keep);

% sort according to .n, and then permute indices_to_keep accordingly
[~,perm] = sort(horzcat(method(indices_to_keep).n),'ascend');
indices_to_keep = indices_to_keep(perm);
% TODO: rewrite with indices_to_remove to speed-up computation.
cleanmethod = method(indices_to_keep);

end


