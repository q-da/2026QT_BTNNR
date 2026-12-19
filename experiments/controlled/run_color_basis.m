function run_color_basis(di)
[here,~,~,ax]=mechanism_setup;names={'silent','news','mobile','container','suzie','bus'};name=names{di};
out=fullfile(here,'color_basis',name);if ~exist(out,'dir'),mkdir(out);end
assert(~exist(fullfile(out,'COMPLETE.txt'),'file'),'Already complete.');
diary(fullfile(out,'experiment.log'));cleanup=onCleanup(@()diary('off'));
rows={};methods={'block_r1','block_r0','slice_r1','slice_r2','channels_r1'};
axes=[1 0 0;2 -1 1;0 0 1]';angles=[pi/6 pi/3 -pi/4];
for mi=1:numel(methods)
 method=methods{mi};D=load(fullfile(here,'results',name,['seed1_context20_' method '.mat']));mask=D.mask;target=D.target;missing=~mask(:,:,target);T=D.T;Xbase=D.X;
 for ri=1:3
  a=axes(:,ri)/norm(axes(:,ri));K=[0 -a(3) a(2);a(3) 0 -a(1);-a(2) a(1) 0];theta=angles(ri);R=eye(3)+sin(theta)*K+(1-cos(theta))*K*K;
  Tr=rotate(T,R);M=qm(Tr,mask);
  if strcmp(method,'channels_r1')
   Xr=zerosq(size(T));
   for gi=unique(D.selectedG)
    maxK=max(D.budgets(D.selectedB(D.selectedG==gi)));snap=fit_mechanism(M,mask,D.gammas(gi),method,ax,maxK);
    for c=find(D.selectedG==gi)
     S=snap{D.budgets(D.selectedB(c))};if c==1,Xr=quaternion(s(Xr),x(S),y(Xr),z(Xr));elseif c==2,Xr=quaternion(s(Xr),x(Xr),y(S),z(Xr));else,Xr=quaternion(s(Xr),x(Xr),y(Xr),z(S));end
    end
   end
  else
   snap=fit_mechanism(M,mask,D.gammas(D.selectedG),method,ax,D.budgets(D.selectedB));Xr=snap{D.budgets(D.selectedB)};
  end
  X=rotate(Xr,R');targetError=r2_block_ops('norm',qm(X(:,:,target)-Xbase(:,:,target),missing))/max(1,r2_block_ops('norm',qm(Xbase(:,:,target),missing)));
  obs=r2_block_ops('norm',qm(X-T,mask));assert(obs<1e-10);
  raw=mechanism_ops('value',T,method,ax);rot=mechanism_ops('value',Tr,method,ax);valueChange=abs(raw-rot)/max(1,abs(raw));
  ps=psnr_missing(X,T,missing,target);baseps=psnr_missing(Xbase,T,missing,target);
  rows(end+1,:)={name,method,ri,baseps,ps,ps-baseps,targetError,valueChange,obs};
  if startsWith(method,'block'),assert(targetError<1e-8 && valueChange<1e-10);end
  save(fullfile(out,sprintf('%s_rotation%d.mat',method,ri)),'R','X','Xr','targetError','mask','target');
  writetable(cell2table(rows,'VariableNames',{'Video','Method','Rotation','OriginalMissingPSNR','RotatedBackMissingPSNR','DeltaPSNR','RecoveryCoordinateError','ObjectiveCoordinateError','ObservedError'}),fullfile(out,'rotation_runs.csv'));
  fprintf('%s %s rotation%d error %.3e deltaPSNR %.4g\n',name,method,ri,targetError,ps-baseps);
 end
end
fid=fopen(fullfile(out,'COMPLETE.txt'),'w');fprintf(fid,'Complete %s\n',datestr(now,30));fclose(fid);
end
function Y=rotate(T,R)
Y=quaternion(s(T),R(1,1)*x(T)+R(1,2)*y(T)+R(1,3)*z(T),R(2,1)*x(T)+R(2,2)*y(T)+R(2,3)*z(T),R(3,1)*x(T)+R(3,2)*y(T)+R(3,3)*z(T));
end
function X=qm(X,mask),X=quaternion(s(X).*mask,x(X).*mask,y(X).*mask,z(X).*mask);end
function value=psnr_missing(X,T,missing,t)
D=cat(3,x(X(:,:,t))-x(T(:,:,t)),y(X(:,:,t))-y(T(:,:,t)),z(X(:,:,t))-z(T(:,:,t)));value=-10*log10(sum(D.^2.*missing,'all')/(3*nnz(missing)));
end
