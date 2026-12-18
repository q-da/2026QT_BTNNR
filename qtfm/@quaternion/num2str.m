function str = num2str(q, fmt)
% NUM2STR Convert quaternion to character array.
% (Quaternion overloading of standard Matlab function.)

% Copyright © 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 2), nargoutchk(0, 1)

if ~isa(q, 'quaternion')
    error(['First parameter must be a quaternion, given: ', class(q)])
end

if ~isnumeric(q.x) && ~islogical(q.x)
    error(['Quaternion input to num2str must have numeric components,', ...
           ' found: ', class(q.x)])
end

% if ~isscalar(q)
%     error(['Implementation restriction: unlike the corresponding ', ...
%            'MATLAB function, num2str cannot handle array inputs.'])
% end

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

% TODO To handle arrays of quaternions, a radically different approach is
% needed. The existing nullminus and plusminus functions assume that there
% is a single quaternion, and taking the absolute value allows the sign to
% be handled as part of the glue that joins up the four components. This
% won't work for arrays - each element has its own sign and the glue needs
% to be a plus sign in all cases. Maybe this isn't worth doing, but the
% MATLAB NUM2STr handles arrays so it would be a shame not to.

rows = size(q, 1);

spaces = blanks(rows).';

if isempty(q.w)
  % The scalar part is empty, so we begin with the x component of q.
  str = [nullminus(q.x) comp2str(q.x) [' * I', repmat(blanks(4), rows - 1, 1)]];
else
  % There is a scalar part, so we start with that,
  % and then add in the x component of q.
  str = [    nullminus(q.w)        comp2str(q.w) spaces];
  str = [str plusminus(q.x) spaces comp2str(q.x) [' * I', repmat(blanks(4), rows - 1, 1)]];
end

str = [str spaces plusminus(q.y) spaces comp2str(q.y) [' * J', repmat(blanks(4), rows - 1, 1)]];
str = [str spaces plusminus(q.z) spaces comp2str(q.z) [' * K', repmat(blanks(4), rows - 1, 1)]];

return

function S = comp2str(X)
% Create a string representation of one component of the quaternion,
% which may be numeric (real or complex) or logical.

if isreal(X) || islogical(X)
    if fmt_provided
        S = num2str(abs(X), fmt);
    else
        S = num2str(abs(X));
    end
else % Complex numeric.
    if fmt_provided
        S = [repmat('(', rows, 1) num2str(X, fmt) repmat(')', rows, 1)];
    else
        S = [repmat('(', rows, 1) num2str(X)      repmat(')', rows, 1)];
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

% $Id: num2str.m 1193 2024-02-29 16:54:48Z sangwine $
