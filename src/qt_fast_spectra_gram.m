function [Aout,Bout,info]=qt_fast_spectra_gram(A,B,p)
% Same full SVT, using Hermitian Gram spectra when numerically separated.
% Full SVD fallback handles small thresholds and ambiguous threshold crossings.
h=size(A,1);w=size(A,2);m=size(A,3);batches=floor(m/2)+1;
FA=fft(A,[],3);FB=fft(B,[],3);left=h<=w;
J=complex(zeros(2*h,2*w,batches));weights=ones(1,batches);
for k=1:batches
    partner=mod(m-k+1,m)+1;
    J(:,:,k)=[FA(:,:,k),FB(:,:,k);-conj(FB(:,:,partner)),conj(FA(:,:,partner))];
    if k==partner,weights(k)=.5;end
end
if left,G=pagemtimes(J,'none',J,'ctranspose');else,G=pagemtimes(J,'ctranspose',J,'none');end
OA=complex(zeros(h,w,m));OB=OA;
info=struct('tail',NaN,'nuclear',NaN,'head',NaN,'shrunkTail',0,'maxRetained',0,'fallbackBlocks',0);
cut=2*p.r;
for k=1:batches
    K=J(:,:,k);H=G(:,:,k);H=(H+H')/2;
    n=size(H,1);bound=max(1,norm(H,1));margin=100*n*eps*bound;
    fallback=p.tau==0 || p.tau^2<=1e4*eps*bound;
    if ~fallback
        [U,e]=eig(H,'vector');[e,order]=sort(real(e),'descend');U=U(:,order);
        fallback=any(abs(e-p.tau^2)<=margin);
    end
    if fallback
        [U,S,V]=svd(K,'econ');d=diag(S);keep=d>p.tau;
        if any(keep),Z=(U(:,keep).*(d(keep)-p.tau)')*V(:,keep)';else,Z=zeros(size(K));end
        info.fallbackBlocks=info.fallbackBlocks+1;
    else
        d=sqrt(max(e,0));keep=d>p.tau;
        if ~any(keep),Z=zeros(size(K));
        elseif left
            Z=U(:,keep)*((1-p.tau./d(keep)).*(U(:,keep)'*K));
        else
            Z=((K*U(:,keep)).*(1-p.tau./d(keep))')*U(:,keep)';
        end
    end
    info.maxRetained=max(info.maxRetained,nnz(keep));
    shrunk=max(d-p.tau,0);info.shrunkTail=info.shrunkTail+weights(k)*sum(shrunk(min(cut,numel(d))+1:end));
    partner=mod(m-k+1,m)+1;
    if k==partner
        OA(:,:,k)=(Z(1:h,1:w)+conj(Z(h+1:end,w+1:end)))/2;
        OB(:,:,k)=(Z(1:h,w+1:end)-conj(Z(h+1:end,1:w)))/2;
    else
        OA(:,:,k)=Z(1:h,1:w);OB(:,:,k)=Z(1:h,w+1:end);
        OA(:,:,partner)=conj(Z(h+1:end,w+1:end));OB(:,:,partner)=-conj(Z(h+1:end,1:w));
    end
end
Aout=ifft(OA,[],3);Bout=ifft(OB,[],3);
end
