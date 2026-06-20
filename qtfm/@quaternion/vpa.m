function x = vpa(q, d)
% VPA  Convert quaternion to variable precision arithmetic.
% (Quaternion overloading of Matlab Symbolic Toolbox function.)

% Copyright © 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

narginchk(1, 2), nargoutchk(0, 1)

persistent symbolic % Testing for the symbolic toolbox takes time, so we do
                    % it once only by using this variable as flag.

if isempty(symbolic)
    version = ver('symbolic');
    if ~isempty(version)
        symbolic = true;
    else
        symbolic = false;
    end
end

if ~symbolic
    error('The MATLAB Symbolic Toolbox is not installed, cannot compute VPA.')
end

if ~isa(q, 'quaternion')
    error(['First argument must be a quaternion, found: ', class(q)])
end

if isa(q.x, 'sym')
    error(['VPA requires a quaternion input with non-symbolic ', ...
           'components, found: ', class(q.x)])
end

if nargin == 1
    if nargout == 0
        overload(mfilename, q);
    else
        x = overload(mfilename, q);
    end
else
    if nargout == 0
        overload(mfilename, q, d);
    else
        x = overload(mfilename, q, d);
    end
end

end

% $Id: vpa.m 1188 2024-02-10 17:44:18Z sangwine $
