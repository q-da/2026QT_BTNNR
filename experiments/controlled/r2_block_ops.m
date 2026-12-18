function varargout=r2_block_ops(action,varargin)
% Pan block map on spatial tensors, its REAL adjoint, and current Definitions 6-8.
% The map uses raw Fourier component coefficients; B'*B=n3*I.
switch action
 case 'blocks', [varargout{1:nargout}]=blocks(varargin{:});
 case 'adjoint', varargout{1}=back(varargin{:});
 case 'head', [varargout{1:nargout}]=head(varargin{:});
 case 'shrink', [varargout{1:nargout}]=shrink(varargin{:});
 case 'objective', varargout{1}=objective(varargin{:});
 case 'norm', varargout{1}=qn(varargin{1});
 case 'inner', varargout{1}=ip(varargin{1},varargin{2});
 otherwise,error('Unknown action');
end
end

function [B,ids]=blocks(T,ax)
m=size(T,3);a=[x(ax(1)) y(ax(1)) z(ax(1))];b=[x(ax(2)) y(ax(2)) z(ax(2))];c=[x(ax(3)) y(ax(3)) z(ax(3))];
A1=a(1)*x(T)+a(2)*y(T)+a(3)*z(T);A2=b(1)*x(T)+b(2)*y(T)+b(3)*z(T);A3=c(1)*x(T)+c(2)*y(T)+c(3)*z(T);
D=r2_fft(quaternion(s(T)),ax(1))+r2_fft(quaternion(A1),ax(1))*ax(1);
O=r2_fft(quaternion(A2),ax(1))*ax(2)+r2_fft(quaternion(A3),ax(1))*ax(3);
B={D(:,:,1)+O(:,:,1)};ids={1};
if mod(m,2)==0,k=m/2+1;B{end+1}=D(:,:,k)+O(:,:,k);ids{end+1}=k;end
for k=2:floor((m+1)/2),p=m-k+2;B{end+1}=[D(:,:,k) O(:,:,k);O(:,:,p) D(:,:,p)];ids{end+1}=[k p];end
end

function T=back(B,ids,sz,ax)
% Real adjoint: project diagonal entries onto span(1,mu), off-diagonal
% entries onto span(alpha,beta), then apply adjoint of the real FFTs.
% MATLAB omits a trailing singleton dimension for a one-frame tensor.
sz(end+1:3)=1;h=sz(1);w=sz(2);m=sz(3);Z=complex(zeros(h,w,m,4));
for j=1:numel(B)
 Y=B{j};ix=ids{j};
 if numel(ix)==1
  k=ix(1);Z(:,:,k,1)=Z(:,:,k,1)+s(Y);
  for a=1:3,Z(:,:,k,a+1)=Z(:,:,k,a+1)+component(Y,ax(a));end
 else
  for t=1:2
   k=ix(t);rr=(t-1)*h+(1:h);cc=(t-1)*w+(1:w);oc=(2-t)*w+(1:w);
   D=Y(rr,cc);O=Y(rr,oc);d0=s(D);d1=component(D,ax(1));o2=component(O,ax(2));o3=component(O,ax(3));
   Z(:,:,k,1)=Z(:,:,k,1)+d0+1i*d1;
   Z(:,:,k,2)=Z(:,:,k,2)+d1-1i*d0;
   Z(:,:,k,3)=Z(:,:,k,3)+o2+1i*o3;
   Z(:,:,k,4)=Z(:,:,k,4)+o3-1i*o2;
  end
 end
end
A=m*real(ifft(Z,[],3));
vx=zeros(h,w,m);vy=vx;vz=vx;
for a=1:3,vx=vx+x(ax(a))*A(:,:,:,a+1);vy=vy+y(ax(a))*A(:,:,:,a+1);vz=vz+z(ax(a))*A(:,:,:,a+1);end
T=quaternion(A(:,:,:,1),vx,vy,vz);
end

function [C,value]=head(T,r,ax)
[B,ids]=blocks(T,ax);Y=cell(size(B));value=0;
for j=1:numel(B)
 p=2*numel(ids{j})*r;
 if p==0,Y{j}=zerosq(size(B{j}));continue;end
 [U,S,V]=svd(adjoint(B{j}),'econ');d=diag(S);value=value+sum(d(1:p))/2;
 Y{j}=fromadjoint(U(:,1:p)*V(:,1:p)');
end
C=back(Y,ids,size(T),ax);
end

function [X,rangeError,discarded]=shrink(T,tauRaw,cap,ax)
% Full version equals prox_{tauRaw/n3 * ||Q(.)||_*}(T).
% cap<Inf is a declared additional numerical rank truncation.
[B,ids]=blocks(T,ax);Y=cell(size(B));discarded=0;total=0;
for j=1:numel(B)
 [U,S,V]=svd(adjoint(B{j}),'econ');d=max(diag(S)-tauRaw,0);
 p=min(numel(d),2*numel(ids{j})*cap);p=floor(p);
 if isinf(cap),p=numel(d);end
 discarded=discarded+sum(d(p+1:end).^2)/2;total=total+sum(d.^2)/2;
 d(p+1:end)=0;Y{j}=fromadjoint((U.*d')*V');
end
X=back(Y,ids,size(T),ax)/size(T,3);
if nargout>1
 recovered=blocks(X,ax);err=0;den=0;
 for j=1:numel(Y),err=err+qn(recovered{j}-Y{j})^2;den=den+qn(Y{j})^2;end
 rangeError=sqrt(err/max(den,eps));discarded=sqrt(discarded/max(total,eps));
end
end

function val=objective(T,r,ax)
[B,ids]=blocks(T,ax);val=0;
for j=1:numel(B),d=svd(adjoint(B{j}));val=val+sum(d(2*numel(ids{j})*r+1:end))/2;end
end
function value=component(T,axis)
value=x(axis)*x(T)+y(axis)*y(T)+z(axis)*z(T);
end
function Q=fromadjoint(J)
[a,b]=size(J);a=a/2;b=b/2;A=J(1:a,1:b);B=J(1:a,b+1:end);C=J(a+1:end,1:b);D=J(a+1:end,b+1:end);
Q=quaternion(real((A+D)/2),real((A-D)/(2i)),real((B-C)/2),real((B+C)/(2i)));
end
function n=qn(Q)
n=sqrt(sum(s(Q).^2+x(Q).^2+y(Q).^2+z(Q).^2,'all'));
end
function value=ip(A,B)
value=sum(s(A).*s(B)+x(A).*x(B)+y(A).*y(B)+z(A).*z(B),'all');
end
