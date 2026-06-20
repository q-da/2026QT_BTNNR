function [tf, message] = verify_basis(basis)
% VERIFY_BASIS tests an orthornormal basis for conformity with the classic
% Hamilton quaternion formulae: i^2 = j^2 = k^2 = ijk = -1.

% Copyright © 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

% The input must be a cell array of exactly four square matrices of
% identical size, which must be a power of 2 (including unity). These
% matrices will be tested against the Hamilton formula, and if they conform
% the result returned will be true, with an empty message string. If any of
% the four does not conform, the result will be false, and the reason will
% be given in the message string.

% The matrices may be numeric or quaternion, thus allowing the inputs
% {1, qi, qj, qk} and {1, -qk, -qj, -qi}, both of which pass the tests.

narginchk(1, 1), nargoutchk(0, 2)

if iscell(basis)
    if ~(isvector(basis) && length(basis) == 4)
        error('Input parameter must have 4 elements, and be a vector.')
    end
else
    error(['Input parameter must be a cell array, found: ', class(basis)])
end

% Now check that the basis obeys the Hamilton rules for i, j, k.

for i = basis
    tf = (isnumeric(i{:}) || isa(i{:}, 'quaternion')) && ismatrix(i{:});
    message = 'Basis must be a cell array of numeric matrices or quaternions.';
    if ~tf, return, end

    S = size(i{:});
    tf = S(1) == S(2); message = 'Basis elements must be square matrices.';
    if ~tf, return, end

    T = S(1);
    tf = 2^round(log2(T)) == T;
    message = 'Basis matrix sizes must be a power of 2.';
    if ~tf, return, end
end

S = cellfun(@size, basis, 'UniformOutput', false);

tf = all(S{1} == S{2}) && all(S{1} == S{3}) && all(S{1} == S{4});
message = 'Basis matrices must all be the same size.';
if ~tf, return, end

[W, X, Y, Z] = basis{:}; % Separate out the four matrices.

tf = all(all(W * X == X));
message = 'First element of basis is not an identity.';
if ~tf, return, end

tf = all(all(X^2 == -W));
message = 'Second element of basis does not obey i^2 = -1.';
if ~tf, return, end

tf = all(all(Y^2 == -W));
message = 'Third element of basis does not obey j^2 = -1.';
if ~tf, return, end

tf = all(all(Z^2 == -W));
message = 'Fourth element of basis does not obey k^2 = -1.';
if ~tf, return, end

tf = all(all(X * Y * Z == -W));
message = 'Elements 2:4 of basis do not obey ijk = -1.';
if ~tf, return, end

message = ''; % tf must be true, all tests passed, therefore no message.

end

% $Id: verify_basis.m 1183 2023-10-17 18:29:04Z sangwine $