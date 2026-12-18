function P = geniso(A, basis, block)
% GENISO Generalized isomorphic matrix representations of (bi)quaternions.
% Computes an isomorphic matrix in one of two possible forms, using a
% four-element basis. ISOGEN computes the inverse.

% This function computes very similar results to the earlier QTFM function
% ADJOINT, but unlike ADJOINT, which uses rather ad-hoc methods, this
% function uses a systematic mathematical method, and more importantly, a
% user-defined basis, which ADJOINT does not.

% Copyright © 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

% basis, if provided, must be a cell array of four square matrices with a
% power of two size. An example is a set of Pauli matrices representing
% {1, i, j, k}, and they must obey the rules for i, j and k, expressed
% as by Hamilton as: i^2=j^2=k^2=-1 and ijk = -1. The default if no basis
% is specified, is a basis constructed from Pauli matrices.

% block, if provided, must be true or false. It controls the layout of the
% result. Two options are possible: true means that each quaternion in A is
% represented by a contiguous block within P (the default). The alternative
% is that P is partitioned into four blocks (2-by-2) with each block
% composed of quaternion components (that is the scalar, x, y, z
% components). The numeric values are the same in each case.

% The size of the output, P, is the product of the sizes of the inputs (A
% and the basis matrices). Thus if the size of A is [m, n] and the basis
% matrices are k square the result will have size k .* [m, n].

% References:
%
% Pauli matrices, https://en.wikipedia.org/wiki/Pauli_matrices, section on
% Quaternions which shows that the matrices must be multiplied by -i.
% Spin (physics), https://en.wikipedia.org/wiki/Spin_(physics)#Higher_spins
% shows that higher order matrices can be formed from Kronecker products,
% presumably on the Pauli matrices, which then have to be multiplied by -i.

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

% Now check that the basis obeys the Hamilton rules for i, j, k.

[tf, message] = verify_basis(basis);

if ~tf, error(message), end
 
% Calculate the representation of A, using the basis. Two possible
% arrangements exist, depending on the ordering of the operands to the
% Kronecker product.

if ispure(A)
    P = zeros(size(A) .* 2, 'like', A.x);
else
    if block
        P = kron(part(A, 1), basis{1});
    else
        P = kron(basis{1}, part(A, 1));
    end
end

for i = 2:4
    if block
        P = P + kron(part(A, i), basis{i});
    else
        P = P + kron(basis{i}, part(A, i));
    end
end

end

% $Id: geniso.m 1195 2024-02-29 16:58:44Z sangwine $