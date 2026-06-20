function disp(o)
% DISP Display array.
% (Octonion overloading of standard Matlab function.)

% Copyright © 2011, 2024 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 1), nargoutchk(0, 0)

% The argument is not checked, since this function is called by Matlab only
% if the argument is an octonion.  There are three cases to be handled:
% empty, a pure octonion, a full octonion.  In the latter two cases,
% the fields may be arrays.

d = size(o);
S = blanks(5);
if isempty(o)
    if sum(d) == 0
        S = [S '[] octonion'];
    else
        S = [S 'Empty octonion'];
        l = length(d);
        if l == 2
            S = [S ' matrix: '];
        else
            S = [S ' array: '];
        end
        for k = 1:l
            S = [S, num2str(d(k))];
            if k == l
                break % If we have just added the last dimension, no need
                      % for another multiplication symbol.
            end
            S = [S, '-by-'];
        end
    end
elseif ismatrix(o) && d(1) == 1 && d(2) == 1
    % Scalar case.    
    S = [S octonion2str(o)];
else
    % Non-scalar case. Build up the string piece by piece, then output it
    % when complete.

    l = length(d);
    for k = 1:l
        S = [S, num2str(d(k))]; %#ok<*AGROW>
        if k == l
            break % If we have just added the last dimension, no need for
                  % another multiplication symbol.
        end
        S = [S, 'x'];
    end
    if isempty(s(o.a)), S = [S, ' pure'];    end
    if ~isreal(o),      S = [S, ' complex']; end
                        S = [S, ' octonion array'];
                           
    % Add some information about the components of the octonion, unless
    % the component type is double (the default - implied).
    
    a = o.a; % Get the first quaternion component of o.
    if ~isa(a.x, 'double')
        S = [S, ' with ', class(a.x), ' components'];
    end
end

disp(S)

end % of main function.

function str = octonion2str(o)

fmt = format; % Find out what the current display format is.

switch fmt.NumericFormat
    case 'short'
        f = '%.4g';
    case 'long'
        if isa(o.a.x, 'single')
            f = '%.7g';
        else % assume double
            f = '%.15g';
        end
    case 'shortE'
        f = '%.4e';
    case 'longE'
        if isa(o.a.x, 'single')
            f = '%.7e';
        else % assume double
            f = '%.15e';
        end
    case {'shortG', 'shortEng'} % There is no printf code for Eng?
        f = '%.4g';
    case {'longG', 'longEng'}
        if isa(o.a.x, 'single')
            f = '%.7g';
        else % assume double
            f = '%.15g';
        end
    case '+'
        warning('Display format ''+'' is not implemented, using default.')
        f = '%.4g';
    case 'bank'
         f = '%.2g';
    case 'hex'
        if isa(o.a.x, 'single')
            f = '%tx';
        else % assume double
            f = '%bx';
        end    
    case 'rational'
        warning('Display format ''rational'' is not implemented, using default.')
        f = '%.4g';
    otherwise
        warning(['Unkown display format', fmt.NumericFormat])
        f = '%.4g';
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

    str = [nullminus(s(o.a)) comp2str(s(o.a)) ' ' ...
           plusminus(t)  ' ' comp2str(t) ' * I'];
end

% Now output the Y/Z/A/B/C/D components, with J/K/L/M/N and suitable
% signs and spaces.

t = y(o.a); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * J'];
t = z(o.a); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * K'];
t = s(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * L'];
t = x(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * M'];
t = y(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * N'];
t = z(o.b); str = [str ' ' plusminus(t) ' ' comp2str(t) ' * O'];

    % TODO See the quaternion/disp function, addnewline function. The same
    % idea needs to be implemented here, to avoid garbled command window
    % output with long symbolic expressions.

    function S = comp2str(X)
        % Create a string representation of one component of the octonion,
        % which may be numeric (real or complex) or a symbolic, or logical.
 
        if isnumeric(X)
            if isreal(X)
                S = num2str(abs(X), f);
            else
                S = ['(' num2str(X, f) ')']; % Complex numeric.
            end
        elseif islogical(X)
            % Logical values cannot be complex (try it, any way you try to
            % make a complex with logical elements, they get converted to
            % double). Hence we can display logicals using the same code as
            % for numerics. We do it separately in case in the future we
            % decide to display logical values as T/F or true/false.
            S = num2str(abs(X), f);
        elseif isa(X, 'sym')
            % We form a string here with surrounding parentheses in some
            % cases and without in others. If the string contains an
            % operator like + ^ or / we put the parentheses in place. If
            % the string is just a variable name, we don't need to,
            % although we don't test for that explicitly at present. This
            % may need review.
            S = char(X);
            if ~isempty(regexp(S, '[\^/+-]', 'once'))
                S = ['(' S ')'];
            end
        else
            error(['Cannot convert octonion with ', class(z(o.a)), ...
                   'elements to a character representation'])
        end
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

% $Id: disp.m 1192 2024-02-29 16:52:47Z sangwine $
