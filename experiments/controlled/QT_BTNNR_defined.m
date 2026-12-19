function [T,history,diagnostics]=QT_BTNNR_defined(observed,mask,opts,ax)
% Definition-aligned block head, with the original Hhalf/T/H/E/Z update order.
% Only observations enter this solver. No hidden truth enters stopping/tuning.
% opts.tau_raw is the raw Pan-block threshold; paper mu=n3/opts.tau_raw.
% opts.rank_cap=Inf thresholds the complete spectrum in Definition 8.
% A finite cap is explicitly an EXTRA approximation to that spectral step.
m=size(observed,3);mu=m/opts.tau_raw;
T=qmask(observed,mask);history=zeros(opts.outer_iters*opts.inner_iters,5);kall=0;
rangeMax=0;discardedMax=0;directionNorms=zeros(opts.outer_iters,1);
for ell=1:opts.outer_iters
 C=r2_block_ops('head',T,opts.r,ax);directionNorms(ell)=r2_block_ops('norm',C);
 E=zerosq(size(T));Z=E;
 for k=1:opts.inner_iters
  previous=T;
  H=project(T+E+(Z+C)/mu,observed,mask);
  W=H-E-Z/mu;
  [candidate,rangeError,discarded]=r2_block_ops('shrink',W,m/mu,opts.rank_cap,ax);
  T=project(candidate,observed,mask);
  H=project(T+E+(Z+C)/mu,observed,mask);
  E=qmask(H-T-Z/mu,~mask);
  residual=T+E-H;Z=Z+mu*residual;
  kall=kall+1;history(kall,:)=[kall,r2_block_ops('norm',T-previous)/max(r2_block_ops('norm',previous),eps),r2_block_ops('objective',T,opts.r,ax)/m,r2_block_ops('norm',residual),discarded];
  rangeMax=max(rangeMax,rangeError);discardedMax=max(discardedMax,discarded);
 end
end
diagnostics=struct('muPaper',mu,'tauRaw',opts.tau_raw,'rankCap',opts.rank_cap,'maxBlockRangeError',rangeMax,'maxDiscardedPostThresholdEnergy',discardedMax,'outerDirectionNorms',directionNorms);
end
function T=qmask(T,mask)
T=quaternion(s(T).*mask,x(T).*mask,y(T).*mask,z(T).*mask);
end
function T=project(T,M,mask)
T=qmask(T,~mask)+qmask(M,mask);
end
