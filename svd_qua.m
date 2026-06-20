
%% The following function gives quaternion svd for a quaternion matrix

function [u,sigma,v]=svd_qua(M,r)
[u0,s0,v0]=svd(M,0); 
u=u0(:,1:r); sigma=s0(1:r,1:r); v=v0(:,1:r);
end