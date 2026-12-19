function [Aout,Bout,info]=qt_fast_spectra_adaptive(A,B,p)
% Exact threshold functional up to controlled eigensolver roundoff.
% A small spectral count selects a computational method, NOT a rank cap.
% Inertia counts every singular value above tau; unreliable cases fall back.
persistent previousKey previousRanks;
h=size(A,1);w=size(A,2);m=size(A,3);batches=floor(m/2)+1;n=min(2*h,2*w);left=h<=w;
key=sprintf('%dx%dx%d_%.15g',h,w,m,p.tau);
if isempty(previousKey)||~strcmp(previousKey,key),previousKey=key;previousRanks=n*ones(1,batches);end
large=n>=512;partialLimit=min(32,floor(n/8));
FA=fft(A,[],3);FB=fft(B,[],3);
J=complex(zeros(2*h,2*w,batches));weights=ones(1,batches);
for k=1:batches
    partner=mod(m-k+1,m)+1;
    J(:,:,k)=[FA(:,:,k),FB(:,:,k);-conj(FB(:,:,partner)),conj(FA(:,:,partner))];
    if k==partner,weights(k)=.5;end
end
if large,gramIndices=1:batches;else,gramIndices=find(previousRanks<=partialLimit);end
if ~isempty(gramIndices)
    if left,G=pagemtimes(J(:,:,gramIndices),'none',J(:,:,gramIndices),'ctranspose');
    else,G=pagemtimes(J(:,:,gramIndices),'ctranspose',J(:,:,gramIndices),'none');end
end
Z=complex(zeros(size(J)));dense=true(1,batches);ranks=zeros(1,batches);
info=struct('tail',NaN,'nuclear',NaN,'head',NaN,'shrunkTail',0,'maxRetained',0,...
    'partialBlocks',0,'zeroBlocks',0,'gramBlocks',0,'svdBlocks',0);
for index=1:numel(gramIndices)
    k=gramIndices(index);K=J(:,:,k);H=G(:,:,index);H=(H+H')/2;
    bound=max(1,norm(H,1));margin=100*n*eps*bound;
    if p.tau==0||p.tau^2<=1e4*eps*bound,continue;end
    accepted=false;d=[];
    if previousRanks(k)<=partialLimit
        [~,D]=ldl(H-p.tau^2*eye(n),'vector');[count,reliable]=positive_inertia(D,margin);
        if reliable&&count==0
            accepted=true;d=[];info.zeroBlocks=info.zeroBlocks+1;
        elseif reliable&&count<=partialLimit
            options=struct('tol',1e-12,'maxit',300,'p',min(n,max(2*count+8,40)),...
                'v0',cos((1:n)')+1i*sin(sqrt(2)*(1:n)'));
            [U,D,flag]=eigs(H,count,'largestreal',options);
            e=real(diag(D));[e,order]=sort(e,'descend');U=U(:,order);
            residual=norm(H*U-U.*e','fro');
            if flag==0&&e(end)>p.tau^2+margin&&residual<max(1,norm(H*U,'fro'))*1e-10
                d=sqrt(e);accepted=true;info.partialBlocks=info.partialBlocks+1;
            end
        end
    end
    if ~accepted&&large
        [U,e]=eig(H,'vector');[e,order]=sort(real(e),'descend');U=U(:,order);
        if ~any(abs(e-p.tau^2)<=margin)
            d=sqrt(max(e,0));accepted=true;info.gramBlocks=info.gramBlocks+1;
        end
    end
    if ~accepted,continue;end
    dense(k)=false;keep=d>p.tau;ranks(k)=nnz(keep);
    if any(keep)
        if left,Z(:,:,k)=U(:,keep)*((1-p.tau./d(keep)).*(U(:,keep)'*K));
        else,Z(:,:,k)=((K*U(:,keep)).*(1-p.tau./d(keep))')*U(:,keep)';end
    end
    shrunk=max(d-p.tau,0);info.shrunkTail=info.shrunkTail+weights(k)*sum(shrunk(min(2*p.r,numel(d))+1:end));
end
denseIndices=find(dense);
if ~isempty(denseIndices)
    [U,S,V]=pagesvd(J(:,:,denseIndices),'econ');d=zeros(n,numel(denseIndices));
    for j=1:numel(denseIndices),d(:,j)=diag(S(:,:,j));end
    shrunk=max(d-p.tau,0);counts=sum(shrunk>0,1);last=max(counts);
    if last>0
        Z(:,:,denseIndices)=pagemtimes(U(:,1:last,:).*reshape(shrunk(1:last,:),1,last,numel(denseIndices)),...
            'none',V(:,1:last,:),'ctranspose');
    end
    ranks(denseIndices)=counts;
    info.shrunkTail=info.shrunkTail+sum(weights(denseIndices).*sum(shrunk(min(2*p.r,n)+1:end,:),1));
    info.svdBlocks=numel(denseIndices);
end
previousRanks=ranks;info.maxRetained=max(ranks);
OA=complex(zeros(h,w,m));OB=OA;
for k=1:batches
    partner=mod(m-k+1,m)+1;
    if k==partner
        OA(:,:,k)=(Z(1:h,1:w,k)+conj(Z(h+1:end,w+1:end,k)))/2;
        OB(:,:,k)=(Z(1:h,w+1:end,k)-conj(Z(h+1:end,1:w,k)))/2;
    else
        OA(:,:,k)=Z(1:h,1:w,k);OB(:,:,k)=Z(1:h,w+1:end,k);
        OA(:,:,partner)=conj(Z(h+1:end,w+1:end,k));OB(:,:,partner)=-conj(Z(h+1:end,1:w,k));
    end
end
Aout=ifft(OA,[],3);Bout=ifft(OB,[],3);
end
function [count,reliable]=positive_inertia(D,margin)
count=0;reliable=true;i=1;n=size(D,1);
while i<=n
    if i<n&&D(i+1,i)~=0
        a=real(D(i,i));c=real(D(i+1,i+1));b=abs(D(i+1,i));
        mid=(a+c)/2;span=hypot((a-c)/2,b);values=[mid+span,mid-span];i=i+2;
    else,values=real(D(i,i));i=i+1;end
    if any(abs(values)<margin),reliable=false;return;end
    count=count+nnz(values>0);
end
end
