function [T, c] = sort_rates(T, C);
% sort rates as needed for our application

[c, permutation] = sort(diag(C), 'ascend');
T = T(permutation, permutation);
