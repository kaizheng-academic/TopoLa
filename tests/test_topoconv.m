% Run from the repository root with addpath('tests'); test_topoconv
function test_topoconv
    root = fileparts(fileparts(mfilename('fullpath')));
    original = path;
    cleanup = onCleanup(@() path(original));
    addpath(root);
    X = [1 2 0; 0 1 0; 2 4 0; -1 0 0];
    for input = {X, X', X(1:3,:), zeros(3,2), ones(1,4), sparse(X)}
        A = input{1};
        G = full(A * A');
        for lambda = [0.03, 1, 12]
            [B, D] = topoconv(A, lambda);
            expected = (G + lambda * eye(size(G))) \ G;
            assert(isequal(size(B), size(A)));
            assert(norm(D - expected, 'fro') < 1e-10);
            assert(norm(B - expected * A, 'fro') < 1e-10);
        end
    end
    % The historical input.mat script uses the reciprocal parameter.
    old = (X' * X + eye(size(X,2)) / 0.1) \ (X' * X);
    assert(norm(topoconv(X, 10) - X * old, 'fro') < 1e-10);
    disp('MATLAB TopoConv checks passed')
end
