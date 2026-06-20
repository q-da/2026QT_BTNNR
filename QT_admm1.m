function [X_opt, iter,errx] = QT_admm1(A, B, X, M, omega, opts,axis,X_fulla,I2)

DISPLAY_EVERY = 10;
rho = 1.05; 
%mu1=0.01; 
max_mu = 1e10; 
admm_tol = 1e-4;
admm_iter = 10;%原500

if ~exist('opts', 'var'),   opts = [];  end

if isfield(opts, 'rho');        rho = opts.rho;              end
if isfield(opts, 'mu');         mu1 = opts.mu;                end
if isfield(opts, 'max_mu');     max_mu = opts.max_mu;        end
if isfield(opts, 'admm_tol');   admm_tol = opts.admm_tol;    end
if isfield(opts, 'admm_iter');	admm_iter = opts.admm_iter;  end

[n1,n2,n3]=size(X);
H=X;
T=X;
E=zerosq(n1,n2,n3);
Z=zerosq(n1,n2,n3);
% Z = (T + E-H) / mu1;
%[rel_errab,errab,AtB] = qtprod(A, B,axis);
[AtB] = qtprod1(A, B,axis);
CT=AtB;
for k = 1 :admm_iter %admm_iter
    % update H_k+0.5

    H=T+E+(Z+CT)/mu1;
    % H=T+(Z+CT)/mu1;

    H_F=[H.s,H.x,H.y,H.z];
    H_F(omega)=X_fulla(omega);
    sx=H_F(:,1:I2,:);xx=H_F(:,I2+1:2*I2,:);yx=H_F(:,2*I2+1:3*I2,:);zx=H_F(:,3*I2+1:4*I2,:);
    H=quaternion(sx,xx,yx,zx);

    %update T_k+1

    
    W=H-E-Z/mu1;
    % W=H-Z/mu1;

    % T = prox_qtnn(W,1/mu1,axis); 
    [rho,T] = prox_qtnn(W,1/mu1,axis); 


    T_F=[T.s,T.x,T.y,T.z];
    T_F(omega)=X_fulla(omega);
    sx=T_F(:,1:I2,:);xx=T_F(:,I2+1:2*I2,:);yx=T_F(:,2*I2+1:3*I2,:);zx=T_F(:,3*I2+1:4*I2,:);
    T=quaternion(sx,xx,yx,zx);

    % update H_k+1
     
    H=T+E+(Z+CT)/mu1;

    H_F=[H.s,H.x,H.y,H.z];
    H_F(omega)=X_fulla(omega);
    sx=H_F(:,1:I2,:);xx=H_F(:,I2+1:2*I2,:);yx=H_F(:,2*I2+1:3*I2,:);zx=H_F(:,3*I2+1:4*I2,:);
    H=quaternion(sx,xx,yx,zx);

    %update E

     E=H-T-Z/mu1;

    E_F=[E.s,E.x,E.y,E.z];
    E_F(omega)=0;
    sx=E_F(:,1:I2,:);xx=E_F(:,I2+1:2*I2,:);yx=E_F(:,2*I2+1:3*I2,:);zx=E_F(:,3*I2+1:4*I2,:);
    E=quaternion(sx,xx,yx,zx);

    % update Z

    Z = Z + (T + E-H) / mu1;
    % Z = Z + 0.01*(T + E-H) / mu1;
    % Z = Z + mu1*(T-H) / mu1;
    

    %%%%mu1的更新
    % mu1=1/rho;




    % T_F=[T.s,T.x,T.y,T.z];
    % T_F(omega)=X_fulla(omega);
    % sx=T_F(:,1:I2,:);xx=T_F(:,I2+1:2*I2,:);yx=T_F(:,2*I2+1:3*I2,:);zx=T_F(:,3*I2+1:4*I2,:);
    % % SX=max(sx,0);xx=max(xx,0);yx=max(yx,0);zx=max(zx,0);
    % T=quaternion(sx,xx,yx,zx);
    % 
    % H_F=[H.s,H.x,H.y,H.z];
    % H_F(omega)=X_fulla(omega);
    % sx=H_F(:,1:I2,:);xx=H_F(:,I2+1:2*I2,:);yx=H_F(:,2*I2+1:3*I2,:);zx=H_F(:,3*I2+1:4*I2,:);
    % % SX=max(sx,0);xx=max(xx,0);yx=max(yx,0);zx=max(zx,0);
    % H=quaternion(sx,xx,yx,zx);
    % 
    % E_F=[E.s,E.x,E.y,E.z];
    % E_F(omega)=0;
    % sx=E_F(:,1:I2,:);xx=E_F(:,I2+1:2*I2,:);yx=E_F(:,2*I2+1:3*I2,:);zx=E_F(:,3*I2+1:4*I2,:);
    % % SX=max(sx,0);xx=max(xx,0);yx=max(yx,0);zx=max(zx,0);
    % E=quaternion(sx,xx,yx,zx);



    X=T;
    % ***** check res *****
    sTap3=tens2mat(s(X),3);
    xTap3=tens2mat(x(X),3);
    yTap3=tens2mat(y(X),3);
    zTap3=tens2mat(z(X),3);

    sT3=tens2mat(s(M),3);
    xT3=tens2mat(x(M),3);
    yT3=tens2mat(y(M),3);
    zT3=tens2mat(z(M),3);

    MaxTap=quaternion(sTap3,xTap3,yTap3,zTap3);
    MaxT=quaternion(sT3,xT3,yT3,zT3);

 
    difT0_compress=MaxT-MaxTap;
    errx(k)=norm([difT0_compress.s,difT0_compress.x,difT0_compress.y,difT0_compress.z],'fro');
    rel_errx=errx(k)/norm([MaxT.s,MaxT.x,MaxT.y,MaxT.z],'fro');
    % errx=norm(difT0_compress,'fro');
    % rel_errx=errx/norm(MaxT,'fro');
    fprintf('iter %d,\t err=%.4f,\t,\t rel_errx=%d,\n', k, errx(k), rel_errx);
    if k>5 && errx(k)>errx(k-1)
        break;
    end
    Xo=X;
end
X_F=[Xo.s,Xo.x,Xo.y,Xo.z];
X_F(omega)=X_fulla(omega);
sx=X_F(:,1:I2,:);xx=X_F(:,I2+1:2*I2,:);yx=X_F(:,2*I2+1:3*I2,:);zx=X_F(:,3*I2+1:4*I2,:);
Xo=quaternion(sx,xx,yx,zx);

X_opt = Xo;
iter = k;
end