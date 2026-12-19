function [Aout,Bout,info]=qt_fast_spectra(A,B,mode,p)
% Exact same structured joint blocks and raw FFT scaling as qt_block_ops.
% No fixed numerical rank cap. Prox retains EVERY singular value above tau.
if strcmp(mode,'prox')&&isfield(p,'backend')&&strcmp(p.backend,'gram')
    [Aout,Bout,info]=qt_fast_spectra_gram(A,B,p);return;
end
if strcmp(mode,'prox')&&isfield(p,'backend')&&strcmp(p.backend,'adaptive')
    [Aout,Bout,info]=qt_fast_spectra_adaptive(A,B,p);return;
end
h=size(A,1);w=size(A,2);m=size(A,3);batches=floor(m/2)+1;
FA=fft(A,[],3);FB=fft(B,[],3);
q=min(2*h,2*w);J=complex(zeros(2*h,2*w,batches));weights=ones(1,batches);
for k=1:batches
    partner=mod(m-k+1,m)+1;
    J(:,:,k)=[FA(:,:,k),FB(:,:,k);-conj(FB(:,:,partner)),conj(FA(:,:,partner))];
    if k==partner,weights(k)=.5;end
end
info=struct('tail',0,'nuclear',0,'head',0,'shrunkTail',0,'maxRetained',0);
if strcmp(mode,'value')
    for k=1:batches
        d=svd(J(:,:,k));cut=min(2*p.r,numel(d));
        info.tail=info.tail+weights(k)*sum(d(cut+1:end));
    end
    Aout=info.tail;Bout=[];return;
end
[U,S,V]=pagesvd(J,'econ');d=zeros(q,batches);
for k=1:batches,d(:,k)=diag(S(:,:,k));end
clear S J;
cut=min(2*p.r,q);
info.nuclear=sum(weights.*sum(d,1));
info.head=sum(weights.*sum(d(1:cut,:),1));
info.tail=sum(weights.*sum(d(cut+1:end,:),1));
if strcmp(mode,'head')
    last=cut;
    if last>0,Z=pagemtimes(U(:,1:last,:),'none',V(:,1:last,:),'ctranspose');end
elseif strcmp(mode,'prox')
    shrunk=max(d-p.tau,0);
    last=max(sum(shrunk>0,1));
    info.maxRetained=last;
    info.shrunkTail=sum(weights.*sum(shrunk(cut+1:end,:),1));
    % Trimming only exactly zero thresholded columns changes neither SVT
    % nor its rank. Keeping just 2*r columns here would change the model.
    if last>0
        Z=pagemtimes(U(:,1:last,:).*reshape(shrunk(1:last,:),1,last,batches),...
            'none',V(:,1:last,:),'ctranspose');
    end
else,error('Unknown spectral operation.');end
if last==0,Z=complex(zeros(2*h,2*w,batches));end
clear U V;
OA=complex(zeros(h,w,m));OB=OA;
for k=1:batches
    partner=mod(m-k+1,m)+1;
    if k==partner
        OA(:,:,k)=(Z(1:h,1:w,k)+conj(Z(h+1:end,w+1:end,k)))/2;
        OB(:,:,k)=(Z(1:h,w+1:end,k)-conj(Z(h+1:end,1:w,k)))/2;
    else
        OA(:,:,k)=Z(1:h,1:w,k);OB(:,:,k)=Z(1:h,w+1:end,k);
        OA(:,:,partner)=conj(Z(h+1:end,w+1:end,k));
        OB(:,:,partner)=-conj(Z(h+1:end,1:w,k));
    end
end
Aout=ifft(OA,[],3);Bout=ifft(OB,[],3);
if strcmp(mode,'head'),Aout=m*Aout;Bout=m*Bout;end
end
