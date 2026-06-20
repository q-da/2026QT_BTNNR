function str = char(q)
% CHAR Create character array (string) from symbolic quaternion.
% (Quaternion overloading of standard Matlab function.)

% Copyright © 2005, 2008, 2010, 2024 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 1), nargoutchk(0, 1)

if ~isa(q.x, 'sym')
    error(['CHAR function handles only SYMBOLIC quaternions, found ' ...
        class(q.x), '. Use NUM2STR for numeric quaternions.'])
end

% There are three cases to be handled. The argument is one of: empty, a
% pure quaternion, a full quaternion.

if isempty(q)
    str = '[] quaternion'; % This case must be handled first because an
    return;                % empty quaternion is not scalar, and the
end                        % next check would fail.

if ~isscalar(q)
    error('char cannot handle a vector or a matrix of quaternions.')
end

if isempty(q.w)
  % The scalar part is empty, so we begin with the x component of q.

  str = [nullminus(q.x) comp2str(q.x) ' * I'];
else
  % There is a scalar part, so we start with that, and then add in the x
  % component of q.
  % TODO What if the scalar part is zero, should we elide it?
  str = [     nullminus(q.w)     comp2str(q.w) ' '   ];
  str = [str, plusminus(q.x) ' ' comp2str(q.x) ' * I'];
end

str = [str ' ' plusminus(q.y) ' ' comp2str(q.y) ' * J'];
str = [str ' ' plusminus(q.z) ' ' comp2str(q.z) ' * K'];

end

function S = comp2str(X)
% Create a string representation of one component of the quaternion.

% We form a string here with surrounding parentheses in some cases and
% without in others. If the string contains an operator like + ^ or / we
% put the parentheses in place. If the string is just a variable name, we
% don't need to, although we don't test for that explicitly at present.
% This may need review.

S = char(X);
if ~isempty(regexp(S, '[\^/+-]', 'once'))
    S = ['(' S ')'];
end
end

function S = plusminus(X)
% Extracts the sign of X and returns the character '-', '+'. The sign
% function doesn't exist for non-numeric values (e.g. logical) which is why
% we check whether X is numeric.

if isnumeric(X) && sign(X) == -1
    S = '-';
else
    S = '+';
end
end

function S = nullminus(X)
% Returns a space or minus according to the sign of X.
if isnumeric(X) && sign(X) == -1
    S = '-';
else
    S = ' ';
end

end

% $Id: char.m 1192 2024-02-29 16:52:47Z sangwine $
