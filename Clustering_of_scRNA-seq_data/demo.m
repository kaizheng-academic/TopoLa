% Compare Louvain before and after one TopoLa step on the same cell graph.
% Run from Clustering_of_scRNA-seq_data. Save these variables in input.mat:
%   A             final SIMLR similarity S or directed scGNN 10-neighbor graph
%   method        'SIMLR' or 'scGNN'
%   lambda_TopoLa positive penalty chosen for this dataset
% Example with the final SIMLR affinity S for Baron_human2:
%          A = S; method = 'SIMLR'; lambda_TopoLa = 10;
%          save('input.mat','A','method','lambda_TopoLa'); demo
addpath('src');
data = load('input.mat', 'A', 'method', 'lambda_TopoLa');
A = data.A;
method = data.method;
lambda_TopoLa = data.lambda_TopoLa;
validateattributes(A, {'numeric','logical'}, {'real','finite','square','nonempty'});
validateattributes(lambda_TopoLa, {'numeric'}, {'real','finite','positive','scalar'});
A = double(A);
gamma = 1;

switch method
    case 'SIMLR'
        assert(issymmetric(A), 'Use the final symmetric SIMLR affinity S.');
        seeds = 0:4;
    case 'scGNN'
        seeds = 5:9;
    otherwise
        error('Set method to SIMLR or scGNN.');
end

% Keep the upstream graph fixed. Filter before Louvain symmetrizes the graph.
[U, Sigma, V] = svd(full(A), 'econ');
s = diag(Sigma);
A_TopoLa = (U .* (s.^3 ./ (s.^2 + double(lambda_TopoLa)))') * V';

% Each column corresponds to one seed. Rows keep the input cell order.
labels = weighted_louvain(A, seeds, gamma);
labels_TopoLa = weighted_louvain(A_TopoLa, seeds, gamma);
save('Louvain_results.mat', 'labels', 'labels_TopoLa', 'method', ...
     'seeds', 'gamma', 'lambda_TopoLa');
