function verify_operator_from_bcirc
% Independent dense quaternion-block construction using complex adjoints.
% It does not use the reduced paired-block packing from the solver.
root=setup_qtbtnnr;work=fullfile(root,'results','theorem');maxNumCompThreads(4);
data=load(fullfile(work,'results','complete_experiment.mat'));
T=data.T;axis=data.axis;[h,w,m,~]=size(T);n=numel(T);
groups={1,[2 4],3};assert(m==4);
F=fft(eye(m))/sqrt(m);
L=blkdiag(kron(F,eye(h)),kron(conj(F),eye(h)));
R=blkdiag(kron(F',eye(w)),kron(F.',eye(w)));
truthBlocks=dense_blocks(T,axis,L,R,groups);projectors=cell(numel(groups),2);
trueRanks=zeros(1,numel(groups));denseTail=0;
for j=1:numel(groups)
    [U,S,V]=svd(truthBlocks{j},'econ');d=diag(S);expected=data.meta(j).ExpectedRank;
    trueRanks(j)=sum(d>1e-10*max(1,d(1)))/2;assert(trueRanks(j)==expected);
    projectors{j,1}=eye(size(U,1))-U(:,1:2*expected)*U(:,1:2*expected)';
    projectors{j,2}=eye(size(V,1))-V(:,1:2*expected)*V(:,1:2*expected)';
    denseTail=denseTail+.5*sum(d(2*expected+1:end));
end
first=dense_normal(zeros(size(T)),axis,L,R,groups,projectors);
K=zeros(numel(first),n);
for k=1:n
    E=zeros(size(T));E(k)=1;K(:,k)=dense_normal(E,axis,L,R,groups,projectors);
end
relativeGramDifference=norm(K'*K-data.N'*data.N,'fro')/norm(data.N'*data.N,'fro');
assert(relativeGramDifference<1e-10);
maximumSingularDifference=0;
for c=1:3
    mask4=repmat(data.masks(:,:,:,c),[1 1 1 4]);
    sd=svd([diag(double(mask4(:)));K],'econ');
    maximumSingularDifference=max(maximumSingularDifference,max(abs(sd-data.singulars{c})));
end
assert(maximumSingularDifference<1e-10&&denseTail<1e-10);
checks=struct('denseBlockRanks',trueRanks,'denseTargetTail',denseTail,...
    'relativeNormalGramDifference',relativeGramDifference,'maximumConditionSingularDifference',maximumSingularDifference,...
    'method','Explicit bcirc, unitary quaternion Fourier similarity, full quaternion block complex adjoints.');
save(fullfile(work,'results','independent_dense_check.mat'),'checks','K','-v7.3');
fid=fopen(fullfile(work,'results','independent_dense_check.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(checks));fclose(fid);
fid=fopen(fullfile(work,'INDEPENDENT_VERIFIED.txt'),'w');fprintf(fid,'Verified %s\n',datestr(now,30));fclose(fid);
fprintf('INDEPENDENT VERIFIED: Gram relative %.4g, all singular values max difference %.4g\n',relativeGramDifference,maximumSingularDifference);
end

function blocks=dense_blocks(T,axis,L,R,groups)
[A,B]=qt_fast_basis(T,axis);[h,w,m]=size(A);
CA=complex(zeros(h*m,w*m));CB=CA;
for i=1:m,for j=1:m
    k=mod(i-j,m)+1;ri=(i-1)*h+(1:h);cj=(j-1)*w+(1:w);
    CA(ri,cj)=A(:,:,k);CB(ri,cj)=B(:,:,k);
end,end
D=L*[CA CB;-conj(CB) conj(CA)]*R;
blocks=cell(1,numel(groups));
for j=1:numel(groups)
    rr=[];cc=[];
    for k=groups{j},rr=[rr,(k-1)*h+(1:h)];cc=[cc,(k-1)*w+(1:w)];end %#ok<AGROW>
    blocks{j}=D([rr,rr+h*m],[cc,cc+w*m]);
end
end
function z=dense_normal(E,axis,L,R,groups,P)
blocks=dense_blocks(E,axis,L,R,groups);z=[];
for j=1:numel(blocks)
    W=P{j,1}*blocks{j}*P{j,2};
    z=[z;real(W(:))/sqrt(2);imag(W(:))/sqrt(2)]; %#ok<AGROW>
end
end
