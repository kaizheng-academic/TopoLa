function X = projsplx_c(Y)
% MATLAB fallback for projsplx_c.c when native MEX cannot be compiled.
%
% Projects each column of Y onto the probability simplex.

X = zeros(size(Y));
for col = 1:size(Y, 2)
    v = Y(:, col);
    u = sort(v, 'descend');
    cssv = cumsum(u) - 1;
    rho_candidates = find(u - cssv ./ (1:numel(u))' > 0);
    if isempty(rho_candidates)
        X(:, col) = ones(size(v)) / numel(v);
        continue;
    end
    rho = rho_candidates(end);
    theta = cssv(rho) / rho;
    X(:, col) = max(v - theta, 0);
end
end
