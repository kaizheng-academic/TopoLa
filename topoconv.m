function [enhanced, D] = topoconv(A, lambda)
%TOPOCONV Refine a real matrix using the manuscript convention for lambda.
%   enhanced = topoconv(A, lambda) returns a matrix of the same size as A.
%   [enhanced, D] also returns the pairwise TopoLa scores between rows.
    validateattributes(A, {'numeric','logical'}, {'2d','nonempty','finite','real'});
    validateattributes(lambda, {'numeric'}, {'scalar','real','finite','positive'});
    [U, S, V] = svd(full(double(A)), 'econ');
    k = min(size(A));
    U = U(:, 1:k);
    V = V(:, 1:k);
    s = diag(S(1:k, 1:k));
    weights = (s ./ hypot(s, sqrt(double(lambda)))).^2;
    enhanced = bsxfun(@times, U, (s .* weights)') * V';
    if nargout > 1
        D = bsxfun(@times, U, weights') * U';
    end
end
