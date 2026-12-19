function run_truncation_examples(di)
root=setup_qtbtnnr(true);[~,~,~,ax]=mechanism_setup;assert(ismember(di,[1 2]),'Use strong_joint or weak_joint.');
here=fullfile(root,'results','truncation');names={'strong_joint','weak_joint'};name=names{di};out=fullfile(here,name);if ~exist(out,'dir'),mkdir(out);end
assert(~exist(fullfile(out,'COMPLETE.txt'),'file'));diary(fullfile(out,'experiment.log'));cleanup=onCleanup(@()diary('off'));
if di<3
 rng(94001);h=24;w=32;m=8;u=[ones(h,1) cos(pi*((1:h)'-.5)/h)];v=[ones(w,1) cos(pi*((1:w)'-.5)/w)];[u,~]=qr(u,0);[v,~]=qr(v,0);A=zeros(h,w,m,3);
 for c=1:3,for t=1:m,A(:,:,t,c)=u*randn(2)*v';end,end
 if di==1,amp=.4;else,amp=.04;end
 A=.5+amp*A/max(abs(A),[],'all');T=quaternion(zeros(h,w,m),A(:,:,:,1),A(:,:,:,2),A(:,:,:,3));r=2;

end
tail=r2_block_ops('objective',T,r,ax);assert(tail<1e-9);save(fullfile(out,'truth.mat'),'T','r','tail');
gammas=[.125 .5 2 8];budgets=[60 180];rows={};tests={};
for rate=[.2 .4 .6],for seed=1:2
 rng(95000+seed);mask=rand(size(T))<rate;validation=mask & rand(size(T))<.1;train=mask & ~validation;trainingM=qm(T,train);observedM=qm(T,mask);
 for method={'truncated','nuclear'}
  if strcmp(method{1},'truncated'),rr=r;else,rr=0;end
  err=zeros(4,2);
  for gi=1:4
   snap=fit(trainingM,train,gammas(gi),rr,ax,180);
   for bi=1:2,err(gi,bi)=mse(snap{bi},T,validation);rows(end+1,:)={name,rate,seed,method{1},rr,gammas(gi),budgets(bi),err(gi,bi)};end
  end
  [best,index]=min(err(:));[gi,bi]=ind2sub(size(err),index);snap=fit(observedM,mask,gammas(gi),rr,ax,budgets(bi));X=snap{bi};obs=r2_block_ops('norm',qm(X-T,mask));assert(obs<1e-10);
  tests(end+1,:)={name,rate,seed,method{1},rr,gammas(gi),budgets(bi),-10*log10(best),-10*log10(mse(X,T,~mask)),obs};
  save(fullfile(out,sprintf('rate%.1f_seed%d_%s.mat',rate,seed,method{1})),'T','X','mask','train','validation','gi','bi','rr');
  writetable(cell2table(rows,'VariableNames',{'Example','Rate','Seed','Method','Rank','Gamma','Updates','ValidationMSE'}),fullfile(out,'validation_runs.csv'));
  writetable(cell2table(tests,'VariableNames',{'Example','Rate','Seed','Method','Rank','Gamma','Updates','ValidationPSNR','MissingPSNR','ObservedError'}),fullfile(out,'test_runs.csv'));
  fprintf('%s rate%.1f seed%d %s r%d gamma%g K%d missingPSNR%.4f\n',name,rate,seed,method{1},rr,gammas(gi),budgets(bi),tests{end,9});
 end
end,end
fid=fopen(fullfile(out,'COMPLETE.txt'),'w');fprintf(fid,'Completed\n');fclose(fid);
end
function snaps=fit(M,mask,gamma,r,ax,maxK)
assert(r2_block_ops('norm',qm(M,~mask))<1e-13);X=M;m=size(M,3);tau=gamma*sqrt(m);snaps=cell(1,2);
for k=1:maxK
 if mod(k-1,60)==0,C=qm(r2_block_ops('head',X,r,ax)/m,~mask);end
 X=r2_block_ops('shrink',X+tau*C,tau,Inf,ax);X=qm(X,~mask)+M;
 if k==60,snaps{1}=X;end;if k==180,snaps{2}=X;end
end
end
function X=qm(X,mask),X=quaternion(s(X).*mask,x(X).*mask,y(X).*mask,z(X).*mask);end
function v=mse(X,T,mask),v=sum(((x(X)-x(T)).^2+(y(X)-y(T)).^2+(z(X)-z(T)).^2).*mask,'all')/(3*nnz(mask));end
