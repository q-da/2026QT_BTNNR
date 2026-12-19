function check_mechanism
[here,~,~,ax]=mechanism_setup;rows={};
for m=[1 5 6]
 rng(77100+m);T=quaternion(randn(5,6,m),randn(5,6,m),randn(5,6,m),randn(5,6,m));
 E=quaternion(randn(5,6,m),randn(5,6,m),randn(5,6,m),randn(5,6,m));E=E/r2_block_ops('norm',E);
 for method={'block_r1','block_r0','slice_r1','slice_r2','channels_r1'}
  if strcmp(method{1},'channels_r1'),T=quaternion(zeros(size(T)),x(T),y(T),z(T));E=quaternion(zeros(size(E)),x(E),y(E),z(E));end
  C=mechanism_ops('head',T,method{1},ax);h=1e-5;
  hp=mechanism_ops('nuclear',T+h*E,method{1},ax)-mechanism_ops('value',T+h*E,method{1},ax);
  hm=mechanism_ops('nuclear',T-h*E,method{1},ax)-mechanism_ops('value',T-h*E,method{1},ax);
  err=abs((hp-hm)/(2*h)-r2_block_ops('inner',C,E));assert(err<1e-7);
  Z=mechanism_ops('prox',T,method{1},ax,0);ident=r2_block_ops('norm',Z-T)/r2_block_ops('norm',T);assert(ident<1e-11);
  rows(end+1,:)={method{1},m,err,ident};
 end
 if m==1,continue;end
 mask=rand(size(T))<.5;M=qm(T,mask);gamma=.4;
 opts=struct('r',1,'tau_raw',gamma*sqrt(m),'rank_cap',Inf,'outer_iters',1,'inner_iters',20);
 native=QT_BTNNR_defined(M,mask,opts,ax);snap=fit_mechanism(M,mask,gamma,'block_r1',ax,20);
 error=r2_block_ops('norm',native-snap{20})/max(1,r2_block_ops('norm',native));assert(error<1e-11);
 fprintf('Existing four-variable recurrence m%d error %.3e\n',m,error);
end
checks=cell2table(rows,'VariableNames',{'Method','Frames','HeadDerivativeError','ZeroThresholdError'});writetable(checks,fullfile(here,'operator_checks.csv'));
fprintf('All %d operator cases and two existing-framework checks passed.\n',height(checks));
end
function X=qm(X,mask),X=quaternion(s(X).*mask,x(X).*mask,y(X).*mask,z(X).*mask);end
