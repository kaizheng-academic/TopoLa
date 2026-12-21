function K = Kbeta(Ks, w, symmetric)
% MATLAB fallback for Kbeta.cpp when native MEX cannot be compiled.
%
% Computes the weighted sum:
%   K = sum_i w(i) * Ks(:,:,i)

if nargin < 3
    symmetric = false;
end

if ndims(Ks) == 2
    n_kernels = 1;
else
    n_kernels = size(Ks, 3);
end

if numel(w) ~= n_kernels
    error('Input dimensions mismatch');
end

K = zeros(size(Ks, 1), size(Ks, 2));
for i = 1:n_kernels
    if w(i) > 1e-8
        if n_kernels == 1
            K = K + w(i) * Ks;
        else
            K = K + w(i) * Ks(:, :, i);
        end
    end
end

if symmetric
    K = triu(K) + triu(K, 1)';
end
end
