function snapshots=fit_mechanism(M,mask,gamma,method,ax,maxUpdates,refresh)
% Same projected recurrence as the existing Hhalf/T/H/E/Z framework with E=Z=0.
% gamma corresponds to raw block/slice threshold gamma*sqrt(n3).
if nargin<6,maxUpdates=100;end
if nargin<7,refresh=Inf;end
assert(r2_block_ops('norm',qm(M,~mask))<1e-13,'Unobserved input is nonzero.');
X=M;tau=gamma*sqrt(size(M,3));snapshots=cell(1,maxUpdates);
for k=1:maxUpdates
 if k==1 || mod(k-1,refresh)==0,C=qm(mechanism_ops('head',X,method,ax),~mask);end
 X=mechanism_ops('prox',X+tau*C,method,ax,tau);X=qm(X,~mask)+M;
 if any(k==[20 60 100 200 300 maxUpdates]),snapshots{k}=X;end
end
end
function X=qm(X,mask),X=quaternion(s(X).*mask,x(X).*mask,y(X).*mask,z(X).*mask);end
