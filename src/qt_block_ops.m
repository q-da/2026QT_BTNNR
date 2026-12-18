function [out,info]=qt_block_ops(T,mode,param)
% Exact joint Pan-block spectra, computed through structured complex blocks.
% T: real double array [height,width,frames,4], ordered [scalar,i,j,k].
% Spectral values equal Definition 7: r omissions for fixed frequencies,
% 2r omissions for paired frequencies. No extra numerical rank cap is used.
% Fourier coefficients below are raw FFTs. They give the blocks of the
% unitarily transformed block-circulant matrix, not unitary ordinary slices.
if nargin<3,param=struct;end
if ~isfield(param,'r'),param.r=1;end
if ~isfield(param,'tau'),param.tau=0;end
if ~isfield(param,'svdBackend'),param.svdBackend='direct';end
if ~isfield(param,'axis')
 a=[1 1 1]/sqrt(3);b=[1 -1 0]/sqrt(2);param.axis=[a;b;cross(a,b)];
end
assert(isreal(T)&&size(T,4)==4,'Expected a real h-by-w-by-m-by-4 array.');
[h,w,m,~]=size(T);axis=param.axis;
assert(norm(axis*axis'-eye(3),'fro')<1e-10,'Axes must be orthonormal.');
if strcmp(mode,'norm'),out=sqrt(sum(T.^2,'all'));info=[];return;end
if strcmp(mode,'head') && param.r==0,out=zeros(size(T));info=struct;return;end
C=zeros(h,w,m,3);
for j=1:3
 C(:,:,:,j)=axis(j,1)*T(:,:,:,2)+axis(j,2)*T(:,:,:,3)+axis(j,3)*T(:,:,:,4);
end
FA=fft(T(:,:,:,1)+1i*C(:,:,:,1),[],3);
FB=fft(C(:,:,:,2)+1i*C(:,:,:,3),[],3);
needOutput=~strcmp(mode,'value');
if needOutput,OA=complex(zeros(h,w,m));OB=OA;end
usePages=needOutput&&strcmp(param.svdBackend,'pages');pageSeconds=0;
if usePages
 batches=floor(m/2)+1;JJ=complex(zeros(2*h,2*w,batches));
 for j=1:batches
  partner=mod(m-j+1,m)+1;
  JJ(:,:,j)=[FA(:,:,j),FB(:,:,j);-conj(FB(:,:,partner)),conj(FA(:,:,partner))];
 end
 timer=tic;[PU,PS,PV]=pagesvd(JJ,'econ');q=min(2*h,2*w);pageD=zeros(q,batches);
 for j=1:batches,pageD(:,j)=diag(PS(:,:,j));end
 if strcmp(mode,'head')
  count=min(2*param.r,q);PZ=pagemtimes(PU(:,1:count,:),'none',PV(:,1:count,:),'ctranspose');
 else
  PZ=pagemtimes(PU.*reshape(max(pageD-param.tau,0),1,q,batches),'none',PV,'ctranspose');
 end
 pageSeconds=toc(timer);
end
info=struct('nuclear',0,'head',0,'tail',0,'blockFrobeniusSquared',0,...
 'shrunkTail',0,'spectralSeconds',pageSeconds,'matrices',0,'partialBlocks',0);
for k=1:floor(m/2)+1
 p=mod(m-k+1,m)+1;
 J=[FA(:,:,k),FB(:,:,k);-conj(FB(:,:,p)),conj(FA(:,:,p))];
 weight=1;if k==p,weight=.5;end
 timer=tic;partial=false;
 adaptive=strcmp(mode,'prox')&&strcmp(param.svdBackend,'adaptive');
 if usePages,d=pageD(:,k);Z=PZ(:,:,k);
 elseif adaptive
  key=sprintf('%dx%d_m%d_f%d_t%.8g',size(J,1),size(J,2),m,k,param.tau);
  [Z,d,partial]=qt_threshold_matrix(J,param.tau,key);
 elseif needOutput,[U,S,V]=svd(J,'econ');d=diag(S);else,d=svd(J);end
 info.spectralSeconds=info.spectralSeconds+toc(timer);info.matrices=info.matrices+1;
 cut=min(2*param.r,numel(d));
 info.nuclear=info.nuclear+weight*sum(d);
 info.head=info.head+weight*sum(d(1:cut));
 info.tail=info.tail+weight*sum(d(cut+1:end));
 info.blockFrobeniusSquared=info.blockFrobeniusSquared+weight*sum(d.^2);
 if partial
  info.partialBlocks=info.partialBlocks+1;
  info.nuclear=NaN;info.tail=NaN;
  info.blockFrobeniusSquared=info.blockFrobeniusSquared-weight*sum(d.^2)+weight*sum(abs(J).^2,'all');
 end
 if ~needOutput,continue;end
 switch mode
  case 'head'
   if ~usePages
    if cut==0,Z=zeros(size(J));else,Z=U(:,1:cut)*V(:,1:cut)';end
   end
  case 'prox'
   shrunk=max(d-param.tau,0);keep=find(shrunk>0);
   if ~adaptive&&~usePages
    if isempty(keep),Z=zeros(size(J));else,Z=(U(:,keep).*shrunk(keep)')*V(:,keep)';end
   end
   info.shrunkTail=info.shrunkTail+weight*sum(shrunk(cut+1:end));
  otherwise,error('Unknown spectral operation: %s',mode);
 end
 if k==p
  OA(:,:,k)=(Z(1:h,1:w)+conj(Z(h+1:end,w+1:end)))/2;
  OB(:,:,k)=(Z(1:h,w+1:end)-conj(Z(h+1:end,1:w)))/2;
 else
  OA(:,:,k)=Z(1:h,1:w);OB(:,:,k)=Z(1:h,w+1:end);
  OA(:,:,p)=conj(Z(h+1:end,w+1:end));OB(:,:,p)=-conj(Z(h+1:end,1:w));
 end
end
if ~needOutput,out=info.tail;return;end
A=ifft(OA,[],3);B=ifft(OB,[],3);
out=zeros(size(T));out(:,:,:,1)=real(A);
parts=cat(4,imag(A),real(B),imag(B));
for j=1:3
 out(:,:,:,j+1)=axis(1,j)*parts(:,:,:,1)+axis(2,j)*parts(:,:,:,2)+axis(3,j)*parts(:,:,:,3);
end
if strcmp(mode,'head'),out=m*out;end
end
