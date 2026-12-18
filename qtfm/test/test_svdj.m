function test_svdj
% Test code for the svdj function.

% This function works on real, complex and quaternion matrices,
% so we need to test it on more than just quaternions.

% Copyright © 2006, 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

disp('Testing Jacobi singular value decomposition ...');

T = 1e-10;

% This is quite a long function because of the need to test the
% function with square, wide and tall arrays, and with 1 or 3
% output parameters.

% Square array.

disp('  svdj on real matrices ...')
disp('  svdj on square array ...')

A = randn(5);

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 1A')

S = svdj(A);
compare(S, diag(B), T, 'svdj failed test 1B')

% Wide array.

disp('  svdj on wide   array ...')

A = randn(5,7);

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 2A')

S = diag(B);
compare(svdj(A), S(1:5), T, 'svdj failed test 2B')

% Tall array.

disp('  svdj on tall   array ...')

A = A.';

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 3A')

S = diag(B);
compare(svdj(A), S(1:5), T, 'svdj failed test 3B')


% Square array.

disp('  svdj on complex matrices ...')
disp('  svdj on square array ...')

A = complex(randn(5), randn(5));

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 1A')

S = svdj(A);
compare(S, diag(B), T, 'svdj failed test 1B')

% Wide array.

disp('  svdj on wide   array ...')

A = complex(randn(5,7), randn(5,7));

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 2A')

S = diag(B);
compare(svdj(A), S(1:5), T, 'svdj failed test 2B')

% Tall array.

disp('  svdj on tall   array ...')

A = A.';

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 3A')

S = diag(B);
compare(svdj(A), S(1:5), T, 'svdj failed test 3B')


% Square array.

disp('  svdj on quaternion matrices ...')
disp('  svdj on square array ...')

A = randq(5) .* randn(5);

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 1A')

S = svdj(A);
compare(S, diag(B), T, 'svdj failed test 1B')

% Wide array.

disp('  svdj on wide   array ...')

A = randq(5,7) .* randn(5,7);

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 2A')

S = diag(B);
compare(svdj(A), S(1:5), T, 'svdj failed test 2B')

% Tall array.

disp('  svdj on tall   array ...')

A = A.';

% Normal decomposition.

[U, B, V] = svdj(A);
compare(U*B*V', A, T,  'svdj failed test 3A')

S = diag(B);
compare(svdj(A), S(1:5), T, 'svdj failed test 3B')

% TODO Insert here test code for complex quaternion matrices. (See the code
% in test_svd.m for suitable tests). The reason we don't do this here is
% that tests showed that we can easily hit the 'No rotations performed
% during sweep' error, for which we currently have no solution. See svdj.m
% line 175.

disp('Passed');

% $Id: test_svdj.m 1185 2023-10-20 09:24:48Z sangwine $
