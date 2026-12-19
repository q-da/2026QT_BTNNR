function run_theorem1_constructed
% Direct finite-dimensional check of Theorem 1, using all quaternion components.
root=setup_qtbtnnr;work=fullfile(root,'results','theorem');
out=fullfile(work,'results');figdir=fullfile(work,'figures');
if ~exist(out,'dir'),mkdir(out);end;if ~exist(figdir,'dir'),mkdir(figdir);end
maxNumCompThreads(4);rng(20261215,'twister');
h=4;w=5;m=4;r=1;n=4*h*w*m;
a=[1 1 1]/sqrt(3);b=[1 -1 0]/sqrt(2);axis=[a;b;cross(a,b)];
u=[1;.8;.65;.9];v=[.9;1;.7;.85;.6];
colors=[.8 .25 .35;.35 .75 .45;.55 .3 .8;.4 .6 .65];
T=zeros(h,w,m,4);
for t=1:m,for c=1:3,T(:,:,t,c+1)=u*v'*colors(t,c);end,end
blocks=block_matrices(T,axis);s=numel(blocks);
meta=struct([]);normalProjectors=cell(s,2);rankTol=1e-10;
frequency=0:floor(m/2);weights=zeros(1,s);
for j=1:s
    k=frequency(j);paired=mod(-k,m)~=k;weights(j)=1;if ~paired,weights(j)=.5;end
    [U,S,V]=svd(blocks{j},'econ');sing=diag(S);
    numericRank=sum(sing>rankTol*max(1,sing(1)));
    expectedComplexRank=2*r;assert(numericRank==expectedComplexRank);
    normalProjectors{j,1}=eye(2*h)-U(:,1:expectedComplexRank)*U(:,1:expectedComplexRank)';
    normalProjectors{j,2}=eye(2*w)-V(:,1:expectedComplexRank)*V(:,1:expectedComplexRank)';
    quaternionRank=numericRank;if ~paired,quaternionRank=numericRank/2;end
    meta(j).Frequency=k;meta(j).Paired=paired;meta(j).BlockRows=h*(1+paired);
    meta(j).BlockColumns=w*(1+paired);meta(j).Rank=quaternionRank;
    meta(j).ExpectedRank=r*(1+paired);meta(j).ComplexRank=numericRank;
    meta(j).MinimumRetained=sing(expectedComplexRank);
    meta(j).LargestOmitted=sing(expectedComplexRank+1);
end
writetable(struct2table(meta),fullfile(out,'exact_block_ranks.csv'));
param=struct('axis',axis,'r',r,'svdBackend','pages');
[trueTail,spectral]=qt_block_ops(T,'value',param);assert(trueTail<1e-10);
assert(abs(spectral.blockFrobeniusSquared-m*sum(T.^2,'all'))<1e-10);
fprintf('TRUTH exact block ranks [%s], tail %.4g, dimension %d\n',num2str([meta.Rank]),trueTail,n);

% N is the real-coordinate normal map. Fixed complex representations have
% doubled Frobenius energy, hence sqrt(1/2); paired reductions have weight 1.
N=zeros(2*numel(blocks{1})*s,n);
for k=1:n
    E=zeros(size(T));E(k)=1;
    N(:,k)=normal_coordinates(E,axis,normalProjectors,weights);
end
normalSingular=svd(N);normalRank=sum(normalSingular>rankTol*max(normalSingular));
fprintf('NORMAL rank %d; tangent dimension %d\n',normalRank,n-normalRank);
E=randn(size(T));F=randn(size(T));
linearError=norm(normal_coordinates(1.3*E-.7*F,axis,normalProjectors,weights)-N*(1.3*E(:)-.7*F(:)));
assert(linearError<1e-10);
fullEnergy=0;eb=block_matrices(E,axis);
for j=1:s,fullEnergy=fullEnergy+weights(j)*sum(abs(eb{j}).^2,'all');end
assert(abs(fullEnergy-m*sum(E.^2,'all'))<1e-9);

% All three patterns have 40 whole pixels observed out of 80 (50%).
base=false(h,w);base(1,:)=true;base(:,1)=true;base(2,2)=true;base(3,3)=true;
assert(nnz(base)==10);
masks=false(h,w,m,3);
for t=1:m,masks(:,:,t,1)=circshift(base,[t-1,mod(2*(t-1),w)]);end
rowMask=false(h,w);rowMask(2,:)=true;rowMask(3:4,1:2)=true;rowMask(3,3)=true;
assert(nnz(rowMask)==10);masks(:,:,:,2)=repmat(rowMask,[1 1 m]);
for t=1:3
    tmp=true(h,w);numberMissing=[7 7 6];tmp(randperm(h*w,numberMissing(t)))=false;
    masks(:,:,t,3)=tmp;
end
names={'Distributed','Missing row','Missing frame'};
opts=struct('axis',axis,'r',r,'mu',20,'outerLimit',50,'innerLimit',100,...
    'outerTolerance',1e-3,'innerTolerance',1e-4,'verbose',false,'spectralBackend','pages');
rows=cell(1,3);recoveries=cell(1,3);histories=cell(1,3);operators=cell(1,3);
singulars=cell(1,3);witnesses=cell(1,3);
for c=1:3
    mask=masks(:,:,:,c);mask4=repmat(mask,[1 1 1 4]);assert(nnz(mask)==40);
    % Unit temporal transformation is a real isometry. Thus replacing
    % G(Z) by P_Omega(delta T), with Z=Q(delta T), preserves singular values.
    L=[diag(double(mask4(:)));N];operators{c}=L;
    singulars{c}=svd(L,'econ');tol=rankTol*singulars{c}(1);
    nullity=sum(singulars{c}<=tol);sigmaMin=singulars{c}(end);
    if c==1,assert(nullity==0);else,assert(nullity>0);end
    observed=T;observed(~mask4)=0;
    [X,history,profile]=qt_complete_fast(observed,mask,opts,T);
    recoveries{c}=X;histories{c}=history;
    relativeError=norm(X(:)-T(:))/norm(T(:));observedResidual=norm(X(mask4)-T(mask4));
    [recoveredTail,~]=qt_block_ops(X,'value',param);assert(observedResidual==0);
    diff=X(:,:,:,2:4)-T(:,:,:,2:4);rgbMissing=repmat(~mask,[1 1 1 3]);
    missingPSNR=-10*log10(mean(diff(rgbMissing).^2));
    witnessRelative=NaN;witnessObs=NaN;witnessTail=NaN;witnessNormal=NaN;
    if c>1
        W=T;if c==2,W(1,:,:,:)=1.2*W(1,:,:,:);else,W(:,:,4,:)=1.2*W(:,:,4,:);end
        D=W-T;witnessRelative=norm(D(:))/norm(T(:));witnessObs=norm(D(mask4));
        witnessTail=qt_block_ops(W,'value',param);witnessNormal=norm(N*D(:));
        wb=block_matrices(W,axis);witnessRanks=zeros(1,s);
        for j=1:s
            sd=svd(wb{j});rk=sum(sd>rankTol*max(1,sd(1)));
            if weights(j)==.5,rk=rk/2;end
            witnessRanks(j)=rk;
        end
        assert(witnessObs==0&&witnessTail<1e-10&&witnessNormal<1e-10);
        assert(all(witnessRanks==[meta.ExpectedRank])&&witnessRelative>0);
        witnesses{c}=struct('alternative',W,'delta',D,'ranks',witnessRanks);
    end
    rows{c}=struct('Mask',names{c},'ObservedPixels',nnz(mask),'ObservedFraction',nnz(mask)/numel(mask),...
        'SigmaMin',sigmaMin,'SigmaMax',singulars{c}(1),'RankTolerance',tol,'Nullity',nullity,...
        'RelativeError',relativeError,'MissingRGB_PSNR',missingPSNR,'ObservedResidual',observedResidual,...
        'RecoveredTail',recoveredTail,'OuterIterations',profile.outerIterations,'InnerUpdates',profile.updates,...
        'WitnessRelativeDifference',witnessRelative,'WitnessObservedResidual',witnessObs,...
        'WitnessTail',witnessTail,'WitnessNormalResidual',witnessNormal);
    fprintf('CASE %s sigmaMin %.8g nullity%d relative %.8g missingPSNR %.5g outer%d inner%d\n',...
        names{c},sigmaMin,nullity,relativeError,missingPSNR,profile.outerIterations,profile.updates);
    caseFolder=fullfile(out,sprintf('case_%d',c));if ~exist(caseFolder,'dir'),mkdir(caseFolder);end
    save(fullfile(caseFolder,'recovery.mat'),'X','mask','opts','profile','history','T','-v7.3');
    writetable(array2table(history.outer,'VariableNames',history.outerColumns),fullfile(caseFolder,'outer_history.csv'));
    writetable(array2table(history.inner,'VariableNames',history.innerColumns),fullfile(caseFolder,'inner_history.csv'));
end
summary=struct2table([rows{:}]);writetable(summary,fullfile(out,'condition_and_recovery.csv'));
save(fullfile(out,'complete_experiment.mat'),'T','u','v','colors','axis','r','meta','opts','masks','normalProjectors',...
    'N','operators','singulars','normalSingular','summary','recoveries','histories','witnesses','linearError','trueTail','-v7.3');

% Independent first-order check in the entire ambient quaternion space.
direction=E/norm(E(:));firstOrder=normals_nuclear(direction,axis,normalProjectors,weights);
steps=10.^(-2:-1:-6);remainder=zeros(size(steps));actualTail=remainder;
for k=1:numel(steps)
    actualTail(k)=qt_block_ops(T+steps(k)*direction,'value',param);
    remainder(k)=abs(actualTail(k)-steps(k)*firstOrder);
end
taylor=table(steps',actualTail',steps'*firstOrder,remainder',remainder'./steps'.^2,...
    'VariableNames',{'Step','Tail','FirstOrder','AbsoluteRemainder','RemainderOverStepSquared'});
writetable(taylor,fullfile(out,'first_order_check.csv'));
assert(all(remainder(1:3)./steps(1:3).^2<100));

f=figure('Visible','off','Color','w','Position',[100 100 1100 420]);
tiledlayout(1,2,'TileSpacing','compact');nexttile;hold on;
for c=1:3,semilogy(1:n,max(singulars{c},1e-18),'LineWidth',1.4,'DisplayName',names{c});end
set(gca,'YScale','log');grid on;xlabel('Singular value index');ylabel('Singular value');legend('Location','southwest');
nexttile;hold on;
for c=1:3,semilogy(histories{c}.inner(:,3),histories{c}.inner(:,8),'LineWidth',1.4,'DisplayName',names{c});end
set(gca,'YScale','log');grid on;xlabel('Cumulative inner updates');ylabel('Relative quaternion tensor error');legend('Location','best');
export_figure(f,fullfile(figdir,'theorem1_condition_and_recovery'));close(f);
f=figure('Visible','off','Color','w','Position',[100 100 1000 700]);tiledlayout(4,4,'TileSpacing','compact');
for t=1:m
    nexttile;image(reshape(T(:,:,t,2:4),h,w,3));daspect([1 1 1]);set(gca,'Visible','off');title(sprintf('Complete frame %d',t));
end
for c=1:3,for t=1:m
    nexttile;image(min(1,max(0,reshape(recoveries{c}(:,:,t,2:4),h,w,3))));daspect([1 1 1]);set(gca,'Visible','off');
    if t==1,title(names{c});end
end,end
export_figure(f,fullfile(figdir,'theorem1_reconstructed_frames'));close(f);
f=figure('Visible','off','Color','w','Position',[100 100 1000 520]);tiledlayout(3,4,'TileSpacing','compact');
for c=1:3,for t=1:m
    nexttile;imagesc(masks(:,:,t,c),[0 1]);daspect([1 1 1]);set(gca,'Visible','off');
    title(sprintf('%s, frame %d',names{c},t));
end,end
colormap(gray);export_figure(f,fullfile(figdir,'theorem1_observation_masks'));close(f);
fid=fopen(fullfile(work,'COMPLETE.txt'),'w');fprintf(fid,'Completed %s\n',datestr(now,30));fclose(fid);
fprintf('COMPLETE: exact ranks, real operator singular values, recovery, ambiguity witnesses, histories and figures saved.\n');
end

function blocks=block_matrices(T,axis)
[A,B]=qt_fast_basis(T,axis);FA=fft(A,[],3);FB=fft(B,[],3);m=size(T,3);
blocks=cell(1,floor(m/2)+1);
for k=1:numel(blocks)
    partner=mod(m-k+1,m)+1;
    blocks{k}=[FA(:,:,k),FB(:,:,k);-conj(FB(:,:,partner)),conj(FA(:,:,partner))];
end
end
function out=normal_coordinates(E,axis,projectors,weights)
blocks=block_matrices(E,axis);out=[];
for j=1:numel(blocks)
    W=projectors{j,1}*blocks{j}*projectors{j,2};
    out=[out;sqrt(weights(j))*real(W(:));sqrt(weights(j))*imag(W(:))]; %#ok<AGROW>
end
end
function value=normals_nuclear(E,axis,projectors,weights)
blocks=block_matrices(E,axis);value=0;
for j=1:numel(blocks),value=value+weights(j)*sum(svd(projectors{j,1}*blocks{j}*projectors{j,2}));end
end
function export_figure(f,base)
savefig(f,[base '.fig']);exportgraphics(f,[base '.png'],'Resolution',240);
exportgraphics(f,[base '.eps'],'ContentType','vector');exportgraphics(f,[base '.pdf'],'ContentType','vector');
end
