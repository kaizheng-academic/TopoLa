% Original input.mat interface. For the direct penalty use topoconv(A, lambda).
% This script uses a scale, so the direct penalty is 1/lambda.
% Step 1: Load matrix A from input.mat
data = load('input.mat');  % Assuming input.mat contains a variable 'A'
A = data.A;

% Step 2: Define the lambda value
lambda = 0.1;  % You can modify this value as needed

% Step 3: Call the TopoLa function to compute the matrix
Matrix = TopoLa_function(A, lambda);

% Step 4: Save the resulting matrix to output.mat
save('output.mat', 'Matrix');

% The TopoLa function
function [Matrix] = TopoLa_function(A, lambda)

    % Perform operations as defined in the TopoLa function
    [n, m] = size(A);

    temp = A;

    % Compute matrix C using the provided equation
    C = (1/lambda * eye(size(temp' * temp)) + temp' * temp) \ (temp' * temp);

    % Compute the resulting matrix
    Matrix = A * C ;

end