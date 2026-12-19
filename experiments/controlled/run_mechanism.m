function run_mechanism(di)
[here,~,src,ax]=mechanism_setup;names={'silent','news','mobile','container','suzie','bus'};name=names{di};
assert(exist(fullfile(here,'operator_checks.csv'),'file')==2,'Check operators first.');
out=fullfile(here,'results',name);if ~exist(out,'dir'),mkdir(out);end
assert(~exist(fullfile(out,'COMPLETE.txt'),'file'),'Already complete.');
diary(fullfile(out,'experiment.log'));cleanup=onCleanup(@()diary('off'));
Tfull=readclip(src,name);[h,w,~]=size(Tfull);gammas=[.125 .5 2 8];budgets=[20 60 100];rows={};tests={};means={};structure={};
conditions={'context01','context05','context10','context20','misaligned20','persistent20'};
for seed=1:2
 rng(82000+seed);maskfull=false(size(Tfull));valfull=maskfull;
 for t=1:20
  indices=randperm(h*w);obs=indices(1:round(.5*h*w));mask0=false(h,w);mask0(obs)=true;
  vv=false(h,w);vv(obs(1:round(.1*numel(obs))))=true;maskfull(:,:,t)=mask0;valfull(:,:,t)=vv;
 end
 for ci=1:numel(conditions)
  condition=conditions{ci};[T,mask,validation,target]=makecase(Tfull,maskfull,valfull,condition,seed);
  train=mask & ~validation;trainingM=qm(T,train);observedM=qm(T,mask);assert(r2_block_ops('norm',qm(trainingM,validation))==0);
  methods={'block_r1'};if strcmp(condition,'context20'),methods={'block_r1','block_r0','slice_r1','slice_r2','channels_r1'};end
  coverage=any(mask(:,:,setdiff(1:size(T,3),target)),3);missing=~mask(:,:,target);coverFraction=nnz(coverage & missing)/nnz(missing);
  [dc0,nc0]=subspace_error(trainingM,T,ax);structure(end+1,:)={name,seed,condition,size(T,3),coverFraction,dc0,nc0};
  for mi=1:numel(methods)
   method=methods{mi};err=zeros(4,3);channelErr=zeros(4,3,3);
   for gi=1:4
    snapshots=fit_mechanism(trainingM,train,gammas(gi),method,ax);
    for bi=1:3
     ec=channel_mse(snapshots{budgets(bi)},T,validation(:,:,target),target);channelErr(gi,bi,:)=ec;
     err(gi,bi)=mean(ec);rows(end+1,:)={name,seed,condition,method,gammas(gi),budgets(bi),ec(1),ec(2),ec(3),err(gi,bi)};
    end
   end
   if strcmp(method,'channels_r1')
    selectedG=zeros(1,3);selectedB=selectedG;chosenVal=zeros(1,3);X=zerosq(size(T));
    for c=1:3,[chosenVal(c),index]=min(reshape(channelErr(:,:,c),[],1));[selectedG(c),selectedB(c)]=ind2sub([4 3],index);end
    for gi=unique(selectedG)
     maxK=max(budgets(selectedB(selectedG==gi)));snapshots=fit_mechanism(observedM,mask,gammas(gi),method,ax,maxK);
     for c=find(selectedG==gi)
      S=snapshots{budgets(selectedB(c))};if c==1,X=quaternion(s(X),x(S),y(X),z(X));elseif c==2,X=quaternion(s(X),x(X),y(S),z(X));else,X=quaternion(s(X),x(X),y(X),z(S));end
     end
    end
    chosenVal=mean(chosenVal);gammaLabel=sprintf('%.4g/%.4g/%.4g',gammas(selectedG));budgetLabel=sprintf('%d/%d/%d',budgets(selectedB));
   else
    [chosenVal,index]=min(err(:));[gi,bi]=ind2sub(size(err),index);snapshots=fit_mechanism(observedM,mask,gammas(gi),method,ax,budgets(bi));X=snapshots{budgets(bi)};
    selectedG=gi;selectedB=bi;gammaLabel=num2str(gammas(gi));budgetLabel=num2str(budgets(bi));
   end
   [ps,fullps,angle,edge,scalar]=metrics(X,T,missing,target);obs=r2_block_ops('norm',qm(X-T,mask));assert(obs<1e-10);
   [dc,nc]=subspace_error(X,T,ax);
   tests(end+1,:)={name,seed,condition,method,size(T,3),gammaLabel,budgetLabel,-10*log10(chosenVal),ps,fullps,angle,edge,scalar,obs,dc,nc};
   save(fullfile(out,sprintf('seed%d_%s_%s.mat',seed,condition,method)),'T','X','mask','train','validation','target','selectedG','selectedB','gammas','budgets','condition','method');
   persist;fprintf('%s seed%d %s %s missingPSNR %.4f\n',name,seed,condition,method,ps);
  end
  Xmean=temporal_mean(observedM,mask);[ps,~,angle,edge,~]=metrics(Xmean,T,missing,target);
  means(end+1,:)={name,seed,condition,size(T,3),coverFraction,ps,angle,edge};persist;
 end
end
fid=fopen(fullfile(out,'COMPLETE.txt'),'w');fprintf(fid,'Complete %s\n',datestr(now,30));fclose(fid);
function persist
 writetable(cell2table(rows,'VariableNames',{'Video','Seed','Condition','Method','Gamma','Updates','ValR','ValG','ValB','ValidationMSE'}),fullfile(out,'validation_runs.csv'));
 writetable(cell2table(tests,'VariableNames',{'Video','Seed','Condition','Method','Frames','SelectedGamma','SelectedUpdates','ValidationPSNR','TargetMissingPSNR','TargetFullPSNR','ColorAngleDegrees','EdgeRMSE','MissingScalarRMS','ObservedError','DCSubspaceError','NonDCSubspaceError'}),fullfile(out,'test_runs.csv'));
 writetable(cell2table(structure,'VariableNames',{'Video','Seed','Condition','Frames','OtherFramesCoverTargetMissing','InitialDCSubspaceError','InitialNonDCSubspaceError'}),fullfile(out,'structure.csv'));
 if ~isempty(means),writetable(cell2table(means,'VariableNames',{'Video','Seed','Condition','Frames','OtherFramesCoverTargetMissing','TargetMissingPSNR','ColorAngleDegrees','EdgeRMSE'}),fullfile(out,'temporal_mean.csv'));end
end
end
function T=readclip(src,name)
if strcmp(name,'bus'),file='bus_cif.yuv';w=352;h=288;else,file=[name '_qcif.yuv'];w=176;h=144;end
[A,~]=qt_read_video(fullfile(src,file),w,h,20);
rr=zeros(24,32,20);gg=rr;bb=rr;
for k=1:20
 rr(:,:,k)=imresize(A(:,:,k,2),[24 32]);
 gg(:,:,k)=imresize(A(:,:,k,3),[24 32]);
 bb(:,:,k)=imresize(A(:,:,k,4),[24 32]);
end
T=quaternion(zeros(size(rr)),rr,gg,bb);
end
function [T,mask,validation,target]=makecase(Tfull,maskfull,valfull,condition,seed)
switch condition
 case 'context01',ids=10;
 case 'context05',ids=8:12;
 case 'context10',ids=5:14;
 otherwise,ids=1:20;
end
target=find(ids==10);T=Tfull(:,:,ids);mask=maskfull(:,:,ids);validation=valfull(:,:,ids);
if strcmp(condition,'persistent20')
 mask=repmat(maskfull(:,:,10),[1 1 20]);validation=repmat(valfull(:,:,10),[1 1 20]);
elseif strcmp(condition,'misaligned20')
 rng(83000+seed);[h,w,m]=size(T);
 for k=setdiff(1:m,target)
  rr=randperm(h);cc=randperm(w);T(:,:,k)=T(rr,cc,k);mask(:,:,k)=mask(rr,cc,k);validation(:,:,k)=validation(rr,cc,k);
 end
end
end
function X=qm(X,mask),X=quaternion(s(X).*mask,x(X).*mask,y(X).*mask,z(X).*mask);end
function ec=channel_mse(X,T,mask,target)
D=cat(3,x(X(:,:,target))-x(T(:,:,target)),y(X(:,:,target))-y(T(:,:,target)),z(X(:,:,target))-z(T(:,:,target)));ec=zeros(1,3);
for c=1:3,A=D(:,:,c);ec(c)=mean(A(mask).^2);end
end
function [ps,fullps,angle,edge,scalar]=metrics(X,T,missing,target)
ec=channel_mse(X,T,missing,target);ps=-10*log10(mean(ec));ec=channel_mse(X,T,true(size(missing)),target);fullps=-10*log10(mean(ec));
A=cat(3,x(X(:,:,target)),y(X(:,:,target)),z(X(:,:,target)));B=cat(3,x(T(:,:,target)),y(T(:,:,target)),z(T(:,:,target)));
norma=sqrt(sum(A.^2,3));normb=sqrt(sum(B.^2,3));valid=missing & normb>1e-6;cosine=sum(A.*B,3)./max(norma.*normb,1e-12);angle=mean(acosd(min(max(cosine(valid),-1),1)));
D=A-B;mh=missing(1:end-1,:)|missing(2:end,:);mw=missing(:,1:end-1)|missing(:,2:end);dh=diff(D,1,1);dw=diff(D,1,2);
edge=sqrt((sum(dh.^2.*mh,'all')+sum(dw.^2.*mw,'all'))/(3*(nnz(mh)+nnz(mw))));S=s(X(:,:,target));scalar=sqrt(mean(S(missing).^2));
end
function [dc,nc]=subspace_error(X,T,ax)
[B,ids]=r2_block_ops('blocks',T,ax);A=r2_block_ops('blocks',X,ax);dc=NaN;num=0;den=0;
for j=1:numel(B)
 [U,S,V]=svd(adjoint(B{j}),'econ');[P,~,Q]=svd(adjoint(A{j}),'econ');p=2*numel(ids{j});
 e=sqrt(max(0,1-(norm(U(:,1:p)'*P(:,1:p),'fro')^2+norm(V(:,1:p)'*Q(:,1:p),'fro')^2)/(2*p)));
 energy=sum(diag(S).^2)/2;
 if isequal(ids{j},1),dc=e;else,num=num+energy*e^2;den=den+energy;end
end
if den>1e-20,nc=sqrt(num/den);else,nc=NaN;end
end
function X=temporal_mean(M,mask)
count=sum(mask,3);R=x(M);G=y(M);B=z(M);r=sum(R,3)./max(count,1);g=sum(G,3)./max(count,1);b=sum(B,3)./max(count,1);
unseen=count==0;r(unseen)=sum(R,'all')/nnz(mask);g(unseen)=sum(G,'all')/nnz(mask);b(unseen)=sum(B,'all')/nnz(mask);
X=quaternion(zeros(size(M)),repmat(r,[1 1 size(M,3)]),repmat(g,[1 1 size(M,3)]),repmat(b,[1 1 size(M,3)]));X=qm(X,~mask)+M;
end
