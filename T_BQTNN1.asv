function [X, psnr1,PS,ssimval,SS,fsim,FS,iter_in,PSNR,FSIM,SSIM] = T_BQTNN1(Tq0, omega,opts,T4d,X_fulla,I2)

M=Tq0;
min_R = 1;
max_R = 1;
out_tol = 1e-3; 
out_iter = 50;
max_P = 255;
method = 'ADMM';    % ADMM or APGL

if ~exist('opts', 'var'),   opts = [];  end

if isfield(opts, 'min_R');      min_R = opts.min_R;         end
if isfield(opts, 'max_R');      max_R = opts.max_R;         end
if isfield(opts, 'out_tol');    out_tol = opts.out_tol;     end
if isfield(opts, 'out_iter');   out_iter = opts.out_iter;	end
if isfield(opts, 'max_P');      max_P = opts.max_P;         end
if isfield(opts, 'method');     method = opts.method;       end

[n1, n2,n3] = size(M);
Erec = zeros(max_R, 1);  % reconstruction error, best value in each rank
Psnr = zeros(max_R, 1);  % PSNR, best value in each rank
time_cost = zeros(max_R, 1);      % consuming time, each rank
iter_outer = zeros(max_R, 1);     % number of outer iterations
iter_total = zeros(max_R, 1);     % number of total iterations
%X_rec = zeros(n1, n2,d, n3, out_iter);  % recovered image under the best rank

best_rank = 0;  % record the best value
best_psnr = 0;
best_erec = 0;

dim = size(M);
norm_M = norm(T4d,'fro');
X = zerosq(dim);
%X(omega) = M(omega);
for R =1:max_R   % search from [min_R, max_R] one by one
    %X_iter = zeros(n1, n2, n3, out_iter);
    
    X_F=zeros(size(X_fulla));
    X_F(omega)=X_fulla(omega);
    sx=X_F(:,1:I2,:);xx=X_F(:,I2+1:2*I2,:);yx=X_F(:,2*I2+1:3*I2,:);zx=X_F(:,3*I2+1:4*I2,:);
    X=quaternion(sx,xx,yx,zx);
    %X(omega) = M(omega);
    t_rank = tic;
    for i = 1 : out_iter%out_iter
        fprintf('rank=%d, outer_iter=%d\n', R, i);
        % [TQX,meanTQ]=preproce(X);
        % 
        % [n1,n2,n3]=size(TQX);
        mu=quaternion(1/sqrt(3),1/sqrt(3),1/sqrt(3));
        alpha=quaternion(1/sqrt(2),-1/sqrt(2),0);
        beta=mu*alpha; beta=v(beta);

        axis=[mu,alpha,beta];

        r=20;
        %固定X求解第一个截断奇异值最优化问题。
        [UT_ctsvd,ST_ctsvd,VT_ctsvd,Tap_ctsvd,err_ctsvd,rel_err_ctsvd,U_cinF,S_cinF,V_cinF]=tsvd_crossquten(X,r,axis);
        A = UT_ctsvd(:, 1:R, :); B = VT_ctsvd(:, 1:R, :);
        [X1, iter_in,err] = QT_admm1(A, B, X, M, omega, opts,axis,X_fulla,I2);
        % Step 2: use ADMM



        %求解第二个优化问题
        % % cTap=zerosq(dim);
        % [UT,ST,VT,Tap,CT,cTap,err,rel_err]=tsvd_crossquten1(X,r,axis,R);%CT=AB,cTap=AB
        % [X1, iter_in,err] = BQT_ADMM(cTap, X, M, omega, opts,axis,X_fulla,I2);
        X=X1;
        XP=[s(X1),x(X1),y(X1),z(X1)];
        MP=[s(M),x(M),y(M),z(M)];
        [psnr1,spsnr]=psnr(XP,MP);
        psnr1
        [ssimval,ssimmap] = ssim(double(tenmat(XP,1)),double(tenmat(MP,1)));
        ssimval
        fsim = FeatureSIM(double(tenmat(XP,1)),double(tenmat(MP,1)));
        fsim
        if err < out_tol
            fprintf('converged at iter=%d(%d)\n\n', i, err);
            break ;
        end                   
    end
    
end

XP=[s(X),x(X),y(X),z(X)];
MP=[s(X),x(M),y(M),z(M)];
[psnr1,spsnr]=psnr(XP,MP);
PSNR=psnr1
[FS, FSIMc] = FeatureSIM(XP, MP);
FSIM=FS
[ssimval,ssimmap] = ssim(double(tenmat(XP,1)),double(tenmat(MP,1)));
SSIM=ssimval
for i=1:20
    sx=s(X);xx=x(X);yx=y(X);zx=z(X);
    XP1=[xx(:,:,i),yx(:,:,i),zx(:,:,i)];
    sm=s(M);xm=x(M);ym=y(M);zm=z(M);
    MP1=[xm(:,:,i),ym(:,:,i),zm(:,:,i)];
    [p1,sp1]=psnr(XP1,MP1);
    PS(i,1)=p1;
    FF=FeatureSIM(XP1, MP1);
    FS(i,1)=FF;
    [S2,SS2]=ssim(double(tenmat(XP1,1)),double(tenmat(MP1,1)));
    SS(i,1)=S2;
end

