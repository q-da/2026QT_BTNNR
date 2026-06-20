function A = isogen(P, basis, block)
% ISOGEN Generalized isomorphic matrix representations of (bi)quaternions.
% Computes a (bi)quaternion matrix from an isomorphic matrix in one of two
% possible forms, using a four-element basis. This function is the inverse
% of ISOGEN (q.v. for further details).

% Copyright © 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

% Reference:
%
% https://stackoverflow.com/questions/26280418/sum-over-blocks-in-a-2d-matrix-matlab
% Accessed 13 October 2023. One of the answers given to the question here
% suggested the idea of reshaping a matrix to a 4D array then summing over
% two of the dimensions. This is used in two different ways below, one of
% which (when block is true) was copied from the clever Stackoverflow
% answer.

narginchk(1, 3), nargoutchk(0, 1)

pauli = {      [1,  0;  0,  1], ...
        -1i .* [0,  1;  1,  0], ...   % These definitions are as given by
        -1i .* [0, -1i; 1i, 0], ...   % the Wolfram Language function
        -1i .* [1,  0;  0, -1]};      % PauliMatrix[k], k = 1,2,3.

if nargin == 1
    basis = pauli; % Define the default Pauli basis,
    block = true;  % and the default layout.
end

if nargin == 2
    if iscell(basis)
        block = true;
    else
        block = basis;
        assert(islogical(block), ...
            ['Layout parameter must be a logical value, found: ', ...
            class(block)])
        assert(isscalar(block), ...
            ['Layout parameter must be a single logical, found: [', ...
            num2str(size(block)), ']'])
        basis = pauli;
    end
end

if nargin == 3
    assert(iscell(basis), ...
        ['Second parameter must be a cell array, found: ', class(basis)])
    assert(islogical(block), ...
        ['Final parameter must be logical, found: ', class(block)])
    assert(isscalar(block), ...
        ['Final parameter must be a single logical, found: [', ...
        num2str(size(block)), ']'])
end

% This function is not a class method (since it's input is not necessarily
% a quaternion), thus we need to check P for sanity.

assert(isnumeric(P) || isa(P, 'sym'), ...
    ['First input must be numeric or symbolic, found: ', class(P)])

% Now check that the basis obeys the Hamilton rules for i, j, k.

[tf, message] = verify_basis(basis);

if ~tf, error(message), end

% Calculate A from P, using the basis, such that P = geniso(A, ...) with
% the same choice of basis and layout.

N = size(basis{1}, 1);
J = size(P, 1)./N;
K = size(P, 2)./N;

O =   ones(J, K, 'like', P);
A = zerosq(J, K, 'like', P);

qbasis = [1, -qi, -qj, -qk] ./ N; % The division by N accounts for the sum
                                  % below where we add N values along one
                                  % of the dimensions.
if block
    for i = 1:4
        R = reshape(kron(O, basis{i}.') .* P, N, J, N, K);
        A = A + squeeze(sum(sum(R, 1), 3)) .* qbasis(i);
    end
else
    for i = 1:4
        R = reshape(kron(basis{i}.', O) .* P, J, N, K, N);
        A = A + squeeze(sum(sum(R, 2), 4)) .* qbasis(i);
    end
end

end

% $Id: isogen.m 1195 2024-02-29 16:58:44Z sangwine $
