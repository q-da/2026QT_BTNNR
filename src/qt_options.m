function opts=qt_options(muModel,r)
% muModel is the coefficient in the paper, not the original raw-FFT code scale.
if nargin<1,muModel=20;end
if nargin<2,r=1;end
a=[1 1 1]/sqrt(3);b=[1 -1 0]/sqrt(2);
opts=struct('axis',[a;b;cross(a,b)],'r',r,'mu',muModel,...
    'outerLimit',50,'innerLimit',100,'outerTolerance',1e-3,...
    'innerTolerance',1e-4,'spectralBackend','pages','svdBackend','pages',...
    'resume',false,'verbose',false,'exportFrames',true,'exportEPS',true);
end
