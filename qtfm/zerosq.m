function E = zerosq(varargin)
% ZEROSQ   N-by-N quaternion matrix of zeros. Takes the same parameters as
% the Matlab function ZEROS (q.v.).

% Copyright © 2008 Stephen J. Sangwine and Nicolas Le Bihan.
% See the file : Copyright.m for further details.

% TODO If the last two varargin parameters are 'like', X, we should replace
% X, if a quaternion with X.x, so that the MATLAB zeros function can work,
% otherwise it will raise an exception. The same applies to onesq, oneso,
% zeroso, zerosv, and zerosvo.

E = quaternion(zeros(varargin{:}));

end

% $Id: zerosq.m 1183 2023-10-17 18:29:04Z sangwine $
