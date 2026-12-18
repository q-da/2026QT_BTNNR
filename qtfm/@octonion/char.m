function str = char(o)
% CHAR Create character array (string).
% (Octonion overloading of standard Matlab function.)

% Copyright © 2011, 2024 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 1), nargoutchk(0, 1)

if ~isa(o.a.x, 'sym')
    error(['CHAR function handles only SYMBOLIC octonions, found ' ...
        class(o.a.x), '. Use NUM2STR for numeric octonions.'])
end

% There are three cases to be handled. The argument is one of: empty, a
% pure octonion, a full octonion.

if isempty(o)
    str = '[] octonion'; % This case must be handled first because an
    return;                % empty octonion is not scalar, and the
end                        % next check would fail.

if ~isscalar(o)
    error('char cannot handle a vector or a matrix.')
end

% First deal with the scalar part (if it exists) and the X or I component
% because the latter needs to be handled differently according as to
% whether the scalar parts exists or is empty.

t = x(o.a);
if isempty(s(o.a))
    % No scalar part exists, so the X component is the first component to
    % be output.

    str = [nullminus(t) comp2str(t) ' * I'];
else
    % There is a scalar part, so we start with that, and then add in the X
    % component.

    str = [nullminus(s(o.a)) comp2str(s(o.a)) ' '  ];
          [str, plusminus(t) ' ' comp2str(t) ' * I'];
end

% Now output the Y/Z/A/B/C/D components, with J/K/L/M/N and suitable
% signs and spaces.

t = y(o.a); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * J'];
t = z(o.a); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * K'];
t = s(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * L'];
t = x(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * M'];
t = y(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * N'];
t = z(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * O'];

end

function S = comp2str(X)
% Create a string representation of one component of the octonion, which
% may be numeric (real or complex) or a symbolic, or logical.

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
