function Y=mechanism_ops(action,T,method,ax,tau)
if nargin<5,tau=0;end
m=size(T,3);r=1;
if strcmp(method,'block_r0'),r=0;elseif strcmp(method,'slice_r2'),r=2;end
if startsWith(method,'block') && m>1
 switch action
  case 'head',Y=r2_block_ops('head',T,r,ax)/m;
  case 'prox',Y=r2_block_ops('shrink',T,tau,Inf,ax);
  case 'value',Y=r2_block_ops('objective',T,r,ax)/m;
  case 'nuclear',Y=r2_block_ops('objective',T,0,ax)/m;
 end
elseif startsWith(method,'slice') || (startsWith(method,'block') && m==1)
 F=r2_fft(T,ax(1));Z=zerosq(size(T));value=0;
 for k=1:m
  [U,S,V]=svd(adjoint(F(:,:,k)),'econ');d=diag(S);
  switch action
   case 'head',Z(:,:,k)=unpack(U(:,1:2*r)*V(:,1:2*r)');
   case 'prox',Z(:,:,k)=unpack((U.*max(d-tau,0)')*V');
   case 'value',value=value+sum(d(2*r+1:end))/2/m;
   case 'nuclear',value=value+sum(d)/2/m;
  end
 end
 if any(strcmp(action,{'value','nuclear'})),Y=value;else,Y=r2_fft(Z,ax(1),true);end
elseif strcmp(method,'channels_r1')
 A=cat(4,x(T),y(T),z(T));F=fft(A,[],3);Z=zeros(size(F),'like',F);value=0;
 for c=1:3,for k=1:m
  [U,S,V]=svd(F(:,:,k,c),'econ');d=diag(S);
  switch action
   case 'head',Z(:,:,k,c)=U(:,1)*V(:,1)';
   case 'prox',Z(:,:,k,c)=(U.*max(d-tau,0)')*V';
   case 'value',value=value+sum(d(2:end))/m;
   case 'nuclear',value=value+sum(d)/m;
  end
 end,end
 if any(strcmp(action,{'value','nuclear'})),Y=value;else,Z=real(ifft(Z,[],3));Y=quaternion(zeros(size(T)),Z(:,:,:,1),Z(:,:,:,2),Z(:,:,:,3));end
else,error('Unknown method');end
end
function Q=unpack(J)
[a,b]=size(J);a=a/2;b=b/2;A=J(1:a,1:b);B=J(1:a,b+1:end);C=J(a+1:end,1:b);D=J(a+1:end,b+1:end);
Q=quaternion(real((A+D)/2),real((A-D)/(2i)),real((B-C)/2),real((B+C)/(2i)));
end
