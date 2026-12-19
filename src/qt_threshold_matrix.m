function [Z,d,partial,used]=qt_threshold_matrix(J,tau,key) %#ok<INUSD>
% Full SVT with threshold-determined rank, not an imposed fixed rank cap.
% Inertia of G-tau^2 I counts all singular values above the threshold.
% Ambiguous pivots or eigenpair convergence failures trigger a full spectrum.
n=min(size(J));left=size(J,1)<=size(J,2);partial=false;
if tau==0,Z=J;d=svd(J);used='identity';return;end
if left,G=J*J';else,G=J'*J;end
G=(G+G')/2;bound=max(1,norm(G,1));margin=100*n*eps*bound;
if tau^2>1e4*eps*bound
 if n>=48
  [~,D]=ldl(G-tau^2*eye(n),'vector');[count,reliable]=positive_inertia(D,margin);
  if reliable && count==0,Z=zeros(size(J));d=[];partial=true;used='inertia_zero';return;end
  if reliable && count<ceil(.6*n) && count>0
   options=struct('tol',1e-11,'maxit',300,'p',min(n,max(2*count+2,40)),...
    'v0',cos((1:n)')+1i*sin(sqrt(2)*(1:n)'));
   [U,D,flag]=eigs(G,count,'largestreal',options);
   eigenvalues=real(diag(D));[eigenvalues,order]=sort(eigenvalues,'descend');U=U(:,order);
   residual=norm(G*U-U.*eigenvalues','fro');
   if flag==0 && eigenvalues(end)>tau^2+margin && residual<max(1,norm(G*U,'fro'))*1e-9
    d=sqrt(eigenvalues);Z=rebuild(J,U,d,tau,left);partial=true;used='inertia_eigs';return;
   end
  end
 end
 [U,L]=eig(G,'vector');[eigenvalues,order]=sort(real(L),'descend');U=U(:,order);
 d=sqrt(max(eigenvalues,0));Z=rebuild(J,U,d,tau,left);used='full_gram';
else
 [U,S,V]=svd(J,'econ');d=diag(S);keep=d>tau;
 if any(keep),Z=(U(:,keep).*(d(keep)-tau)')*V(:,keep)';else,Z=zeros(size(J));end
 used='full_svd';
end
end
function Z=rebuild(J,U,d,tau,left)
keep=d>tau;
if ~any(keep),Z=zeros(size(J));return;end
if left,Z=U(:,keep)*((1-tau./d(keep)).*(U(:,keep)'*J));
else,Z=((J*U(:,keep)).*(1-tau./d(keep))')*U(:,keep)';end
end
function [count,reliable]=positive_inertia(D,margin)
count=0;reliable=true;i=1;n=size(D,1);
while i<=n
 if i<n && D(i+1,i)~=0
  a=real(D(i,i));c=real(D(i+1,i+1));b=abs(D(i+1,i));
  mid=(a+c)/2;span=hypot((a-c)/2,b);ev=[mid+span,mid-span];i=i+2;
 else,ev=real(D(i,i));i=i+1;end
 if any(abs(ev)<margin),reliable=false;return;end
 count=count+nnz(ev>0);
end
end
