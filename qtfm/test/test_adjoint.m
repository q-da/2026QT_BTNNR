function test_adjoint
% Test code for the quaternion adjoint and unadjoint functions and the
% geniso/isogen functions.

% Copyright © 2007, 2010, 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

disp('Testing adjoint/unadjoint and geniso/isogen ...');

% Create test matrices in various sizes and test adjoint/unadjoint.

for N=1:9

    q = randq(N);
    
    if any(any(unadjoint(adjoint(q)) ~= q))
        error(['quaternion/adjoint/unadjoint failed test 1 ',...
               'with matrix of size ', num2str(N)]);
    end
    
    if any(any(unadjoint(adjoint(q, 'real'), 'real') ~= q))
        error(['quaternion/adjoint/unadjoint failed test 2 ',...
               'with matrix of size ', num2str(N)]);
    end
    
    if any(any(unadjoint(adjoint(q, 'block'), 'block') ~= q))
        error(['quaternion/adjoint/unadjoint failed test 3 ',...
               'with matrix of size ', num2str(N)]);
    end
    
    if any(any(unadjoint(adjoint(q, 'real', 'block'), ...
                                    'real', 'block') ~= q))
        error(['quaternion/adjoint/unadjoint failed test 4 ',...
               'with matrix of size ', num2str(N)]);
    end

end

% Create a complex quaternion test matrix.

q = complex(randq(4), randq(4));

% Test 5 is not exact, like the other tests, so we must use compare and
% give a tolerance for the comparison. This is because the complex adjoint
% of a complex quaternion matrix mixes the elements of the original matrix
% in making the adjoint, whereas in other cases, the elements are simply
% repositioned with or without negation yielding exact reconstruction.

T = 1e-12;


compare(q, unadjoint(adjoint(q, 'complex'), 'complex'), T, ...
    'quaternion/adjoint/unadjoint failed test 5.');

if any(any(unadjoint(adjoint(q, 'quaternion'), 'quaternion') ~= q))
    error('quaternion/adjoint/unadjoint failed test 6A.');
end

if any(any(unadjoint(adjoint(q, 'quaternion', 'block'), ...
                                'quaternion', 'block') ~= q))
    error('quaternion/adjoint/unadjoint failed test 6B.');
end

% Test the geniso and isogen functions, using the default basis, but with
% options for the layout (including the default).

for N=1:9

    q = randq(N);
    
    if any(any(isogen(geniso(q)) ~= q))
        error(['quaternion/geniso/isogen failed test 7 ',...
               'with matrix of size ', num2str(N)]);
    end
    
    if any(any(isogen(geniso(q, false), false) ~= q))
        error(['quaternion/geniso/isogen failed test 8 ',...
               'with matrix of size ', num2str(N)]);
    end
    
    if any(any(isogen(geniso(q, true), true) ~= q))
        error(['quaternion/geniso/isogen failed test 9 ',...
               'with matrix of size ', num2str(N)]);
    end

end

% Now test with complex quaternions, with a user-specified basis.

basis = {adjoint(q1), adjoint(-qk), adjoint(-qj), adjoint(-qi)};

q = complex(randq(4), randq(4));

compare(q, isogen(geniso(q, basis), basis), T, ...
    'quaternion/geniso/isogen failed test 10.');

compare(q, isogen(geniso(q, basis, false), basis, false), T, ...
    'quaternion/geniso/isogen failed test 11.');

disp('Passed');

% $Id: test_adjoint.m 1184 2023-10-19 17:14:20Z sangwine $
