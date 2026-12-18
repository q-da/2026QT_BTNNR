function [T,history,profile]=qt_complete(observed,mask,opts,truth)
% Literal spatial-coordinate implementation of the manuscript update order.
% mask has the same h-by-w-by-m-by-4 layout as observed, or h-by-w-by-m.
% Ground truth is OPTIONAL and used only for diagnostics, never for stopping.
if nargin<4,truth=[];end
if size(mask,4)==1,mask=repmat(logical(mask),[1 1 1 4]);end
assert(isequal(size(mask),size(observed)));
assert(all(observed(~mask)==0),'Unobserved input must be zero.');
T=observed;m=size(T,3);p=struct('r',opts.r,'axis',opts.axis);
if isfield(opts,'svdBackend'),p.svdBackend=opts.svdBackend;end
history.inner=zeros(0,9);history.outer=zeros(0,8);
profile=struct('headSeconds',0,'proxSeconds',0,'projectionSeconds',0,'valueSeconds',0,'updates',0,'outerIterations',0);
firstOuter=1;elapsedBefore=0;
if isfield(opts,'resume')&&opts.resume&&isfield(opts,'checkpointFile')&&exist(opts.checkpointFile,'file')
 saved=load(opts.checkpointFile);
 assert(isequal(size(saved.T),size(T))&&saved.opts.mu==opts.mu&&saved.opts.r==opts.r,'Checkpoint settings differ.');
 assert(all(saved.T(mask)==observed(mask)),'Checkpoint observations differ.');
 T=saved.T;history=saved.history;profile=saved.profile;
 firstOuter=profile.outerIterations+1;
 if ~isempty(history.outer),elapsedBefore=history.outer(end,8);end
 if isfield(opts,'verbose')&&opts.verbose,fprintf('Resuming after outer iteration %d\n',firstOuter-1);end
 if ~isempty(history.outer)&&history.outer(end,4)<=opts.outerTolerance,firstOuter=opts.outerLimit+1;end
end
solverTimer=tic;
for outer=firstOuter:opts.outerLimit
 previousOuter=T;
 timer=tic;C=qt_block_ops(T,'head',p);profile.headSeconds=profile.headSeconds+toc(timer);
 E=zeros(size(T));Z=E;mu=opts.mu;
 for inner=1:opts.innerLimit
  previous=T;timer=tic;
  Hhalf=project(T+E+(Z+C)/mu);
  W=Hhalf-E-Z/mu;
  profile.projectionSeconds=profile.projectionSeconds+toc(timer);
  timer=tic;p.tau=m/mu;[candidate,detail]=qt_block_ops(W,'prox',p);
  profile.proxSeconds=profile.proxSeconds+toc(timer);
  timer=tic;
  T=project(candidate);
  H=project(T+E+(Z+C)/mu);
  E=H-T-Z/mu;E(mask)=0;
  residual=T+E-H;Z=Z+mu*residual;
  profile.projectionSeconds=profile.projectionSeconds+toc(timer);
  profile.updates=profile.updates+1;
  change=qn(T-previous);relative=change/max(1,qn(previous));
  observedError=qn((T-observed).*mask);gt=NaN;
  if ~isempty(truth),gt=qn(T-truth)/max(eps,qn(truth));end
  history.inner(end+1,:)=[outer,inner,profile.updates,change,relative,qn(residual),observedError,gt,detail.shrunkTail];
  if ~all(isfinite(T),'all'),error('Non-finite iterate at outer %d inner %d',outer,inner);end
  if change<=opts.innerTolerance,break;end
 end
 timer=tic;objective=qt_block_ops(T,'value',p);profile.valueSeconds=profile.valueSeconds+toc(timer);
 outerChange=qn(T-previousOuter);gt=NaN;
 if ~isempty(truth),gt=qn(T-truth)/max(eps,qn(truth));end
 history.outer(end+1,:)=[outer,profile.updates,objective,outerChange,outerChange/max(1,qn(previousOuter)),qn((T-observed).*mask),gt,elapsedBefore+toc(solverTimer)];
 profile.outerIterations=outer;
 if isfield(opts,'verbose')&&opts.verbose
  fprintf('outer %d inner %d tail %.8g change %.4g observed %.2e elapsed %.1fs\n',outer,inner,objective,outerChange,history.outer(end,6),toc(solverTimer));
 end
 if isfield(opts,'checkpointFile')&&~isempty(opts.checkpointFile)
  save(opts.checkpointFile,'T','history','profile','opts','-v7.3');
 end
 if outerChange<=opts.outerTolerance,break;end
end
profile.totalSeconds=elapsedBefore+toc(solverTimer);
history.innerColumns={'Outer','Inner','Update','AbsoluteChange','RelativeChange','PrimalResidual','ObservedResidual','ReferenceRelativeError','PreProjectionCandidateTail'};
history.outerColumns={'Outer','Updates','TailObjective','AbsoluteChange','RelativeChange','ObservedResidual','ReferenceRelativeError','ElapsedSeconds'};
 function X=project(X)
  X(mask)=observed(mask);
 end
end
function n=qn(A),n=sqrt(sum(A.^2,'all'));end
