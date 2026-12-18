function a = normq(q)
% NORMQ Norm of a quaternion, the sum of the squares of the components.
% The norm is also equal to the product of a quaternion with its conjugate.

% Copyright © 2009, 2010, 2023 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

% Up to revision 1113 this function used a direct addition of the squared
% components of the quaternion. However, careful study of some cases in the
% test code where the modulus was computed inaccurately in the case of
% biquaternions, revealed that catastrophic cancellation was to blame for
% errors. The code below therefore uses Kahan summation to reduce errors.
% There is a (small) cost to this in extra numerical operations, of course.

narginchk(1, 1), nargoutchk(0, 1);

if isreal(q) || isa(q.x, 'sym') % but not complex quaternions! See below.
    if isempty(q.w)
        a = kahan_sum(        q.x.^2, q.y.^2, q.z.^2);
    else
        a = kahan_sum(q.w.^2, q.x.^2, q.y.^2, q.z.^2);
    end
else % complex quaternions
    rx = real(q.x); ix = imag(q.x);
    ry = real(q.y); iy = imag(q.y);
    rz = real(q.z); iz = imag(q.z);

    if isempty(q.w)
        a = complex(kahan_sum(rx.^2, -ix.^2,  ...
                              ry.^2, -iy.^2,  ...
                              rz.^2, -iz.^2), ...
               2 .* kahan_sum(rx .* ix, ...
                              ry .* iy, ...
                              rz .* iz));
    else
        rw = real(q.w); iw = imag(q.w);

        a = complex(kahan_sum(rw.^2, -iw.^2,  ...
                              rx.^2, -ix.^2,  ...
                              ry.^2, -iy.^2,  ...
                              rz.^2, -iz.^2), ...
               2 .* kahan_sum(rw .* iw, ...
                              rx .* ix, ...
                              ry .* iy, ...
                              rz .* iz));
    end    
end

end

function s = kahan_sum(varargin)
% Reference: Kahan summation algorithm, Wikipedia (English) accessed 21
% October 2023. https://en.wikipedia.org/wiki/Kahan_summation_algorithm

    s = 0;
    c = 0;

    for i = 1:length(varargin)
        % s = s + varargin{i}; % This line should replace the two below
                               % for standard summation.
        y = varargin{i} + c;
        [s, c] = twosum(s, y);
    end
end

function [s, t] = twosum(a, b)
% Reference: 2Sum, Wikipedia (English) accessed 21 October 2023.
% https://en.wikipedia.org/wiki/2Sum

    s  = a + b;
    a1 = s - b;
    b1 = s - a1;
    da = a - a1;
    db = b - b1;
    t  = da + db;
end

% $Id: normq.m 1187 2024-02-10 17:41:12Z sangwine $
