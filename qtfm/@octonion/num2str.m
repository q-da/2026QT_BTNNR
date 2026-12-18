function str = num2str(q, fmt)
% NUM2STR Convert octonion to character array.
% (Octonion overloading of standard Matlab function.)

% Copyright © 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 2), nargoutchk(0, 1)

if ~isa(q, 'octonion')
    error(['First parameter must be an octonion, given: ', class(q)])
end

if ~isnumeric(q.a.x) && ~islogical(q.a.x)
    error(['Octonion input to num2str must have numeric components,', ...
           ' found: ', class(q.a.x)])
end

if ~isscalar(q)
    error(['Implementation restriction: unlike the corresponding ', ...
           'MATLAB function, num2str cannot handle array inputs.'])
end

fmt_provided = nargin == 2;

if fmt_provided
    % We need to check for certain formats where minus signs should be
    % suppressed (e.g. hex). The approach here may be too simplistic, and
    % in need of refinement, but it should catch hex, octal, and unsigned
    % cases.
    suppress_signs = ~isempty(regexp(fmt, '%[btxouX]', 'once'));
else
    suppress_signs = false;
end

% Create the output character row vector.

if isempty(q.a.w)
  % The scalar part is empty, so we begin with the x component of q.a.
  str = [nullminus(q.a.x) comp2str(q.a.x) ' * I'];
else
  % There is a scalar part, so we start with that,
  % and then add in the x component of q.
  str = [    nullminus(q.a.w)     comp2str(q.a.w) ' '];
  str = [str plusminus(q.a.x) ' ' comp2str(q.a.x) ' * I'];
end

str = [str ' ' plusminus(q.a.y) ' ' comp2str(q.a.y) ' * J'];
str = [str ' ' plusminus(q.a.z) ' ' comp2str(q.a.z) ' * K'];

str = [str ' ' plusminus(q.b.w) ' ' comp2str(q.b.w) ' * L'];
str = [str ' ' plusminus(q.b.x) ' ' comp2str(q.b.x) ' * M'];
str = [str ' ' plusminus(q.b.y) ' ' comp2str(q.b.y) ' * N'];
str = [str ' ' plusminus(q.b.z) ' ' comp2str(q.b.z) ' * O'];

return

function S = comp2str(X)
% Create a string representation of one component of the octonion,
% which may be numeric (real or complex) or logical.

if isreal(X) || islogical(X)
    if fmt_provided
        S = num2str(abs(X), fmt);
    else
        S = num2str(abs(X));
    end
else % Complex numeric.
    if fmt_provided
        S = ['(' num2str(X, fmt) ')'];
    else
        S = ['(' num2str(X)      ')'];
    end
end

end

function S = plusminus(X)
    % Extracts the sign of X and returns the character '-', '+'. The
    % sign function doesn't exist for non-numeric values (e.g. logical)
    % which is why we check whether X is numeric.

    if suppress_signs
        S = '+';
    elseif isnumeric(X) && sign(X) == -1
        S = '-';
    else
        S = '+';
    end
end

function S = nullminus(X)
    % Returns empty or minus according to the sign of X.
    if suppress_signs
        S = '';
    elseif isnumeric(X) && sign(X) == -1
        S = '-';
    else
        S = '';
    end
end

end

% $Id: num2str.m 1192 2024-02-29 16:52:47Z sangwine $

% Created automatically from the quaternion function
% of the same name on 06-Nov-2023, then edited manually.