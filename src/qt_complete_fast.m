function [T,history,profile]=qt_complete_fast(observed,mask,opts,truth)
% Algebraic implementation of the ORIGINAL primary-tensor updates.
% For a shared whole-pixel mask, the original auxiliary updates give
% W=P_Omega(observed)+P_Omega^c(T+C/mu) exactly in real arithmetic.
% Thus auxiliary arrays can be eliminated without changing the T recurrence.
% Parameters, joint blocks, soft thresholds and stopping rules are unchanged.
if nargin<4,truth=[];end
if size(mask,4)>1
    assert(isequal(mask,repmat(mask(:,:,:,1),[1 1 1 4])),'Fast path requires shared masks.');
    mask=mask(:,:,:,1);
end
mask=logical(mask);mask4=repmat(mask,[1 1 1 4]);
assert(all(observed(~mask4)==0));
axis=opts.axis;m=size(observed,3);
[observedA,observedB]=qt_fast_basis(observed,axis);A=observedA;B=observedB;
if ~isempty(truth),[truthA,truthB]=qt_fast_basis(truth,axis);truthNorm=max(eps,qn(truthA,truthB));end
history.inner=zeros(opts.outerLimit*opts.innerLimit,9);history.outer=zeros(opts.outerLimit,8);
profile=struct('headSeconds',0,'proxSeconds',0,'projectionSeconds',0,'valueSeconds',0,...
    'updates',0,'outerIterations',0,'spectralPasses',0,'maxRetained',0);
p=struct('r',opts.r,'tau',m/opts.mu);
if isfield(opts,'spectralBackend'),p.backend=opts.spectralBackend;end
solverTimer=tic;timer=tic;
[CA,CB,~]=qt_fast_spectra(A,B,'head',p);
profile.headSeconds=toc(timer);profile.spectralPasses=1;
currentNorm=qn(A,B);
for outer=1:opts.outerLimit
    outerA=A;outerB=B;outerNorm=currentNorm;
    DA=CA/opts.mu;DB=CB/opts.mu;DA(mask)=0;DB(mask)=0;
    for inner=1:opts.innerLimit
        timer=tic;
        [nextA,nextB,detail]=qt_fast_spectra(A+DA,B+DB,'prox',p);
        profile.proxSeconds=profile.proxSeconds+toc(timer);
        profile.spectralPasses=profile.spectralPasses+1;
        profile.maxRetained=max(profile.maxRetained,detail.maxRetained);
        timer=tic;
        nextA(mask)=observedA(mask);nextB(mask)=observedB(mask);
        change=qn(nextA-A,nextB-B);relative=change/max(1,currentNorm);
        A=nextA;B=nextB;currentNorm=qn(A,B);
        profile.projectionSeconds=profile.projectionSeconds+toc(timer);
        profile.updates=profile.updates+1;gt=NaN;
        if ~isempty(truth),gt=qn(A-truthA,B-truthB)/truthNorm;end
        history.inner(profile.updates,:)=[outer,inner,profile.updates,change,relative,NaN,0,gt,detail.shrunkTail];
        assert(all(isfinite(A),'all')&&all(isfinite(B),'all'),'Non-finite iterate.');
        if change<=opts.innerTolerance,break;end
    end
    % The objective and next outer direction use the same input tensor.
    % One block decomposition supplies both, instead of computing it twice.
    timer=tic;[CA,CB,outerDetail]=qt_fast_spectra(A,B,'head',p);
    profile.valueSeconds=profile.valueSeconds+toc(timer);
    profile.spectralPasses=profile.spectralPasses+1;
    outerChange=qn(A-outerA,B-outerB);gt=NaN;
    if ~isempty(truth),gt=qn(A-truthA,B-truthB)/truthNorm;end
    history.outer(outer,:)=[outer,profile.updates,outerDetail.tail,outerChange,...
        outerChange/max(1,outerNorm),0,gt,toc(solverTimer)];
    profile.outerIterations=outer;
    if isfield(opts,'verbose')&&opts.verbose
        fprintf('fast outer %d inner %d tail %.8g change %.4g elapsed %.2fs\n',outer,inner,outerDetail.tail,outerChange,toc(solverTimer));
    end
    if outerChange<=opts.outerTolerance,break;end
end
T=qt_fast_unbasis(A,B,axis);T(mask4)=observed(mask4);
profile.totalSeconds=toc(solverTimer);
history.inner=history.inner(1:profile.updates,:);history.outer=history.outer(1:profile.outerIterations,:);
history.innerColumns={'Outer','Inner','Update','AbsoluteChange','RelativeChange','PrimalResidualNotEvaluated','ObservedResidual','ReferenceRelativeError','PreProjectionCandidateTail'};
history.outerColumns={'Outer','Updates','TailObjective','AbsoluteChange','RelativeChange','ObservedResidual','ReferenceRelativeError','ElapsedSeconds'};
end
function v=qn(A,B),v=hypot(norm(A(:)),norm(B(:)));end
