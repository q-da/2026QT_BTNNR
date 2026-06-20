% Test script for the Quaternion Toolbox for Matlab.

% Copyright © 2005, 2006, 2009, 2010, 2013, 2017
% Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

% This script runs a series of test functions, each designed to test one
% or more functions in the toolbox. No errors should be generated and the
% script should run to completion. The first functions run are designed to
% verify the installation and environment before running the tests proper.

test_version;
test_path;

% Output some diagnostic information about where the test code is running
% from, for use in diagnosing problems reported by users who may have paths
% and so on set up incorrectly.

V = qtfm_version;
disp(['QTFM version number reported as : ', V])
clear V
disp(['QTFM root directory reported as : ', qtfm_root])
disp(['Running test code from directory: ', pwd])
if strcmp(pwd, [qtfm_root, filesep, 'test']) == 0
    error('Test code is not running from the qtfm root/test directory.')
end

% Check that quaternion function dot.m has been deleted. (This function
% was renamed scalar_product after release 1.0, because the dot function
% in Matlab computes an inner product of two vectors, and QTFM should be
% consistent with this.)

if dot(qi,qj) == 0
    error('QTFM file dot.m from previous releases must be deleted.');
end

% Warn the user about the commutator and associator functions, which were
% replaced by class methods with release 2.2.

f = [qtfm_root, filesep, 'commutator.m'];
if exist(f, 'file')
    warning(['Obsolete file: ', f, ' should be deleted.'])
end

f = [qtfm_root, filesep, 'associator.m'];
if exist(f, 'file')
    warning(['Obsolete file: ', f, ' should be deleted.'])
end
clear f

% Get the current status of backtrace and verbose (see the WARNING function
% in the MATLAB documentation), and set both to off. This reduces the
% output during the various tests to a minimum statement, without a
% detailed stack backtrace. To get a stack backtrace, an individual test
% can be run manually with the backtrace enabled.

Backtrace = warning('query','backtrace');
Verbose   = warning('query','verbose');

warning('off','backtrace');
warning('off','verbose');

% Now run the tests. The sequence is important, in order to test simple
% functionality first, before testing more complex functions that depend on
% the simpler ones.

tic;
test_fundamentals
test_octonion_fundamentals
test_quaternion_identities
test_octonion_identities
test_overloads
test_sum_diff
test_adjoint
test_sqrt
test_cd
test_exp
test_log
test_mat
test_power
test_slerp
test_trigonometric
test_inverse_trig
test_hyperbolic
test_inverse_hyperbolic
test_isocomplex
test_orthonormal
test_inv
test_octonion_matrix_inverses
test_qdft
test_qfft
test_fft
test_mustard
test_householder
test_svd
test_svdj
test_eig
test_conv
test_lu
test_qr
test_bsxfun
test_matfuns
test_factorq
test_peirce
test_polar
toc
disp('All numeric tests completed without error.')

% Restore the warning status to what it was before the list of tests above.

warning(Backtrace);
warning(Verbose);


V = ver('symbolic');

if isempty(V)
    disp('Symbolic Toolbox is not present, skipping tests.')
else
    % Measure the time separately for testing symbolic function, so that we can
    % see any effect of the symbolic code on the numeric computations.
    tic
    test_symbolic
    toc
end

disp('All tests completed without error.')

% $Id: test.m 1195 2024-02-29 16:58:44Z sangwine $
