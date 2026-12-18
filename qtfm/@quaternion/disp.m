function disp(q)
% DISP Display array.
% (Quaternion overloading of standard Matlab function.)

% Copyright © 2005, 2008, 2010, 2024 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 1), nargoutchk(0, 0)

% The argument is not checked, since this function is called by Matlab only
% if the argument is a quaternion.  There are three cases to be handled:
% empty, a pure quaternion, a full quaternion.  In the latter two cases,
% the fields may be arrays.

d = size(q);
S = blanks(5);
if isempty(q)
    if sum(d) == 0
        S = [S '[] quaternion'];
    else
        S = [S 'Empty quaternion'];
        l = length(d);
        if l == 2
            S = [S ' matrix: '];
        else
            S = [S ' array: '];
        end
        for k = 1:l
            S = [S, num2str(d(k))]; %#ok<AGROW> 
            if k == l
                break % If we have just added the last dimension, no need
                      % for another multiplication symbol.
            end
            S = [S, '-by-']; %#ok<AGROW> 
        end
    end
elseif isscalar(q)
    S = [S quaternion2str(q)];
else
    % Non-scalar case. Build up the string piece by piece, then output it
    % when complete. We output only a description, the function SHOW is
    % used to output numerical values or expressions.

    l = length(d);
    for k = 1:l
        S = [S, num2str(d(k))]; %#ok<AGROW> 
        if k == l
            break % If we have just added the last dimension, no need for
                  % another multiplication symbol.
        end
        S = [S, 'x']; %#ok<AGROW> 
    end
    if isempty(q.w), S = [S, ' pure'];    end
    if ~isreal(q),   S = [S, ' complex']; end
                     S = [S, ' quaternion array'];
                           
    % Add some information about the components of the quaternion, unless
    % the component type is double (the default - implied).

    if ~isa(q.x, 'double')
        S = [S, ' with ', class(q.x), ' components'];
    end
end

disp(S)

end % of main function

function str = quaternion2str(q)

fmt = format; % Find out what the current display format is.

switch fmt.NumericFormat
    case 'short'
        f = '%.4g';
    case 'long'
        if isa(q.x, 'single')
            f = '%.7g';
        else % assume double
            f = '%.15g';
        end
    case 'shortE'
        f = '%.4e';
    case 'longE'
        if isa(q.x, 'single')
            f = '%.7e';
        else % assume double
            f = '%.15e';
        end
    case {'shortG', 'shortEng'} % There is no printf code for Eng?
        f = '%.4g';
    case {'longG', 'longEng'}
        if isa(q.x, 'single')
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
        if isa(q.x, 'single')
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

% Lines of greater than about 5950 characters seem to cause text overwrite
% in the MATLAB command window. To prevent this from happening, we insert a
% newline after each component of the quaternion if the length exceeds 5000.
% This doesn't fix a problem if one component has a length greater than
% 5000, but that is done in the MATLAB char function. (Long strings are
% only likely in the symbolic case.)

last_newline = 0; % Used below to control output of newlines as
                  % needed (only when the line lengths exceed 5000 chars).

if isempty(q.w)
  % The scalar part is empty, so we begin with the x component of q.

  str = addnewline([nullminus(q.x) comp2str(q.x) ' * I']);
else
  % There is a scalar part, so we start with that, and then add in the x
  % component of q.
  str = addnewline([     nullminus(q.w)     comp2str(q.w) ' ']);
  str = addnewline([str, plusminus(q.x) ' ' comp2str(q.x) ' * I']);
end

str = addnewline([str ' ' plusminus(q.y) ' ' comp2str(q.y) ' * J']);
str = addnewline([str ' ' plusminus(q.z) ' ' comp2str(q.z) ' * K']);

    function S = addnewline(X)
    % Add a newline if the length added since the last newline
    % is greater than 5000.
    if length(X) - last_newline > 5000
        S = [X, newline];
        last_newline = length(S);
    else
        S = X;
    end
    end % of addnewline.

    function S = comp2str(X)
    % Create a string representation of one component of the quaternion,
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
        % We have just called MATLAB's char function on a single
        % component of a quaternion. If the output is longer than 5000
        % characters or so, it is going to be garbled on the command
        % window, so we truncate it and add an ellipsis and newline.
        % This will only happen with symbolic values.
        % Not ideal, but it's a workaround for now (September 2022).
        if length(S) > 5000
            S = [S(1:5000), '...', newline];
        end
        if ~isempty(regexp(S, '[\^/+-]', 'once'))
            S = ['(' S ')'];
        end
    else
        error(['Cannot convert quaternion with ', class(q.x), ...
            'elements to a character representation'])
    end
    end % of comp2str.

end % of quaternion2str.

function S = plusminus(X)
% Extracts the sign of X and returns the character '-', '+'. The sign
% function doesn't exist for non-numeric values (e.g. logical) which is why
% we check whether X is numeric.

if isnumeric(X) && sign(X) == -1
    S = '-';
else
    S = '+';
end
end % of plusminus.

function S = nullminus(X)
% Returns a space or minus according to the sign of X.
if isnumeric(X) && sign(X) == -1
    S = '-';
else
    S = ' ';
end
end % of nullminus.

% $Id: disp.m 1192 2024-02-29 16:52:47Z sangwine $
