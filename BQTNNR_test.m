%% The code tests the images from yuvfiles:
% the videos are downloaded from
% http://trace.eas.asu.edu/yuv/


clc
clear
% addpath('qtfm')
% %addpath('tensorlab4.0beta')
% addpath('D:\matlab_code\tensorlab_2016')
%% ======= load datasets ======
for Iter=6

    if Iter==1
        rng('default')
        fid = fopen('bus_cif.yuv','r');
        row=176*2;col=144*2;%画面尺寸大小，CIF图像大小的YUV序列(176*144)
    elseif Iter==2
        rng('default')
        fid = fopen('container_qcif.yuv','r');
        row=88*2;col=72*2;
    elseif Iter==3
        rng('default')
        fid = fopen('mobile_qcif.yuv','r');
        row=88*2;col=72*2;
    elseif Iter==4
        rng('default')
        fid = fopen('news_qcif.yuv','r');
        row=88*2;col=72*2;
    elseif Iter==5
        rng('default')
        fid = fopen('silent_qcif.yuv','r');
        row=88*2;col=72*2;
    else
        rng('default')
        fid = fopen('suzie_qcif.yuv','r');
        row=88*2;col=72*2;
    end
    frames=20; % total=300
    [Tq,TR,TG,TB]=readdata(fid,row,col,frames);
    % images(:,:,1)=R(:,:,frames)';%测试
    % images(:,:,2)=G(:,:,frames)';
    % images(:,:,3)=B(:,:,frames)';
    % figure,imshow(images)
    ima=zeros(col,row,3,frames);
    for i=1:frames
        ima(:,:,:,i)=cat(3,TR(:,:,i)',TG(:,:,i)',TB(:,:,i)');
    end
    imshow(ima(:,:,:,1))
    T4d=ima;
    [n1,n2,n3]=size(Tq);
    SS=zeros(n2,n1,n3);XX=zeros(n2,n1,n3);YY=zeros(n2,n1,n3);ZZ=zeros(n2,n1,n3);
    Ss=s(Tq);Xx=x(Tq);Yy=y(Tq);Zz=z(Tq);
    for i=1:n3
        SS(:,:,i)=Ss(:,:,i)';
        XX(:,:,i)=Xx(:,:,i)';
        YY(:,:,i)=Yy(:,:,i)';
        ZZ(:,:,i)=Zz(:,:,i)';
    end
    Tq0=quaternion(SS,XX,YY,ZZ);

    [TQ,meanTQ]=preproce(Tq0);

    %% create files directory information
    admm_result = './result/admm/video';
    apgl_result = './result/apgl/video';
    if ~exist(admm_result, 'dir'),	mkdir(admm_result);	end
    if ~exist(apgl_result, 'dir'),  mkdir(apgl_result);	end

    % 指定概率
    mu=[0.2 0.2 0.3 0.3 0.3;
        0.1 0.8 1 1 1;
        0.5 0.5 0.1 0.1 0.1;
        0.5 0.8 1 1 2;
        0.5 1 1 1 2.5;
        0.5 0.8 1 1 2];

    plost=[0.9 0.8 0.7 0.6 0.5];
    for pind=1:5
        opts.lost = plost(pind);       % percentage of lost elements in matrix %65
        %% parameter configuration
        image_id = 1;           % select an image for experiment
        mask_id  = 1;           % select a mask for experiment

        opts.block = 0;         % 1 for block occlusion, 0 for random noise
        %opts.lost = 0.80;       % percentage of lost elements in matrix %65
        opts.save_eps = 0;      % save eps figure in result directory
        % it requires to test all ranks from min_R to max_R, note that different
        % images have different ranks, and various masks affect the ranks, too.

        opts.min_R = 1;         % minimum rank of chosen image
        opts.max_R = 1;%6        % maximum rank of chosen image

        opts.out_iter = 1;%50     % maximum number of outer iteration
        opts.out_tol = 1e-3;    % tolerance of outer iteration

        opts.mu = mu(Iter,pind);%%%%%0.0001         % mu of ADMM optimization
        opts.rho = 1.15; %%%%%%%%%%%       % rho of ADMM optimization 1.15
        opts.max_mu = 1e10;     % max value of mu
        opts.admm_iter = 1;   % maximum number of ADMM iteration
        opts.admm_tol = 1e-4;   % tolerance of ADMM iteration

        opts.lambda = 1e-2;     % lambda of APGL optimization
        opts.apgl_iter = 200;   % maximum number of APGL iteration
        opts.apgl_tol = 1e-4;   % tolerance of APGL iteration

        opts.maxP = 255;        % max pixel value

        opts.block = 0;         % 1 for block occlusion, 0 for random noise
        % opts.lost = 0.90;       % percentage of lost elements in matrix %65
        opts.save_eps = 0;      % save eps figure in result directory
        opts.maxP = 255;        % max pixel value%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


        % 指定概率
        probability_of_one = 0.50;% 生成1的概率为30%
        % 生成三维数组
        [n1, n2,n3] = size(Tq0);
        array_size = [n1, n2, n3]; % 三维数组的大小为n1xn2xn3
        % 生成随机数组
        random_array = rand(array_size);
        % 使用指定概率生成0和1的数组
        binary_array = random_array < probability_of_one;
        mask=double(binary_array);
        omega1 = find(mask);
        omegac1=find(1-mask);
        MAP=zeros(n1,n2,n3);
        MAP(omega1)=1;
        M_full=[MAP,MAP,MAP,MAP];
        bi=M_full==1;
        mask1=double(bi);
        omega=find(mask1);


        X_fulla = [s(Tq0),x(Tq0),y(Tq0),z(Tq0)];%I1*4I2*I3
        min_X = min(X_fulla(:));
        max_X = max(X_fulla(:));
        X_full = opts.maxP * (X_fulla - min_X) / (max_X - min_X);

        [n1, n2, n3] = size(X_full);
        [~,I2,~]=size(s(Tq0));
        fprintf('use video: %d x %d x %d ', n1, n2, n3);

        if opts.block
            % block occlusion
            mask = double(imread(mask_list{mask_id}));
            mask = mask ./ max(mask(:));       % index matrix of the known elements
            fprintf('mask: %s.\n', mask_list{mask_id});
            omegaa = find(mask);
        else
            lost = opts.lost;
            fprintf('loss: %d%% elements are randomly missing\n', lost*100);
            %     % random loss 1, same along all channels
            %     rnd_idx = double(rand(n1,n2) < (1-para.lost));
            %     mask = repmat(rnd_idx, [1 1 n3]); % index matrix of the known elements
            % random loss 2, different positions along all channels
            mask = double(rand(n1,n2,n3) < (1-lost));
            omegaa = find(mask);
        end


        %X_full=basketball;
        omega=omegaa;%basketball test
        X_F=zeros(size(X_fulla));
        X_F(omega)=X_fulla(omega);
        sx=X_F(:,1:I2,:);xx=X_F(:,I2+1:2*I2,:);yx=X_F(:,2*I2+1:3*I2,:);zx=X_F(:,3*I2+1:4*I2,:);
        tqxf=quaternion(sx,xx,yx,zx);
        %% tensor truncated tensor nuclear norm, using ADMM
        fprintf('ADMM method to recover an image with missing pixels\n');
        opts.method = 'ADMM';
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        tic;
        % [X, psnr1] = T_BQTNN(Tq0, omega,omegac, opts,T4d);
        [X, psnr1,PS,ssimval,SSM,fsim,FS,iter_in,PSNR,FSIM,SSIM] = T_BQTNN1(Tq0, omega, opts,T4d,X_fulla,I2);
        t1=toc;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        Xx=x(X);Xy=y(X);Xz=z(X);
        [n1,n2,n3]=size(Xx);
        Xfull=zeros(n1,n2,3,n3);

        for i=1:n3
            Xfull(:,:,:,i)=cat(3,Xx(:,:,i),Xy(:,:,i),Xz(:,:,i));
        end

        %模糊
        qXt=zeros(n1,n2,3,n3);
        %qX=zerosq(n1,n2,n3);
        qX=tqxf;
        qXx=x(qX);qXy=y(X);qXz=z(qX);
        for i=1:n3
            qXt(:,:,:,i)=cat(3,qXx(:,:,i),qXy(:,:,i),qXz(:,:,i));
        end

        %原始
        qYt=zeros(n1,n2,3,n3);
        qY=zerosq(n1,n2,n3);
        qY=Tq0;
        qYx=x(qY);qYy=y(qY);qYz=z(qY);
        for i=1:n3
            qYt(:,:,:,i)=cat(3,qYx(:,:,i),qYy(:,:,i),qYz(:,:,i));
        end


        % for i = 1 : n3%300
        %     %disp([num2str(i) ' / ' num2str(n3)]);
        %     subplot(1,3,1); imshow(qYt(:,:,:,i)); axis off;%imagesc
        %     colormap(gray);title('original video');
        %     subplot(1,3,2); imshow(qXt(:,:,:,i)); axis off;
        %     colormap(gray);title('blured video');
        %     subplot(1,3,3); imshow(Xfull(:,:,:,i)); axis off;
        %     colormap(gray);title('recovered video');
        %     pause(.1);
        % end
        %
        % %画第n张原图
        % for i=20
        % imshow(qYt(:,:,:,i));
        % end
        %
        % %画第n张模糊图
        % for i=20
        % imshow(qXt(:,:,:,i));
        % end
        %
        % %画第n张恢复图
        % for i=20
        % imshow(Xfull(:,:,:,i));
        % end

        % data1container1=qYt;
        % data1container1b=qXt;
        % data1container1r=Xfull;
        % data1container1re=[mean(PS),mean(FS),mean(SSM),opts.mu,iter_in,t1]
        % save('data1container1.mat','data1container1','data1container1b','data1container1r','data1container1re')

        if Iter==1
            if pind==1
                data1bus1=qYt;
                data1bus1b=qXt;
                data1bus1r=Xfull;
                data1bus1re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1bus1.mat','data1bus1','data1bus1b','data1bus1r','data1bus1re')
            elseif pind==2
                data1bus2=qYt;
                data1bus2b=qXt;
                data1bus2r=Xfull;
                data1bus2re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1bus2.mat','data1bus2','data1bus2b','data1bus2r','data1bus2re')
            elseif pind==3
                data1bus3=qYt;
                data1bus3b=qXt;
                data1bus3r=Xfull;
                data1bus3re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1bus3.mat','data1bus3','data1bus3b','data1bus3r','data1bus3re')
            elseif pind==4
                data1bus4=qYt;
                data1bus4b=qXt;
                data1bus4r=Xfull;
                data1bus4re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1bus4.mat','data1bus4','data1bus4b','data1bus4r','data1bus4re')
            else
                data1bus5=qYt;
                data1bus5b=qXt;
                data1bus5r=Xfull;
                data1bus5re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1bus5.mat','data1bus5','data1bus5b','data1bus5r','data1bus5re')
            end

        elseif Iter==2
            if pind==1
                data1container1=qYt;
                data1container1b=qXt;
                data1container1r=Xfull;
                data1container1re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1container1.mat','data1container1','data1container1b','data1container1r','data1container1re')
            elseif pind==2
                data1container2=qYt;
                data1container2b=qXt;
                data1container2r=Xfull;
                data1container2re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1container2.mat','data1container2','data1container2b','data1container2r','data1container2re')
            elseif pind==3
                data1container3=qYt;
                data1container3b=qXt;
                data1container3r=Xfull;
                data1container3re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1container3.mat','data1container3','data1container3b','data1container3r','data1container3re')
            elseif pind==4
                data1container4=qYt;
                data1container4b=qXt;
                data1container4r=Xfull;
                data1container4re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1container4.mat','data1container4','data1container4b','data1container4r','data1container4re')
            else
                data1container5=qYt;
                data1container5b=qXt;
                data1container5r=Xfull;
                data1container5re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1container5.mat','data1container5','data1container5b','data1container5r','data1container5re')
            end
        elseif Iter==3
            if pind==1
                data1mobile1=qYt;
                data1mobile1b=qXt;
                data1mobile1r=Xfull;
                data1mobile1re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1mobile1.mat','data1mobile1','data1mobile1b','data1mobile1r','data1mobile1re')
            elseif pind==2
                data1mobile2=qYt;
                data1mobile2b=qXt;
                data1mobile2r=Xfull;
                data1mobile2re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1mobile2.mat','data1mobile2','data1mobile2b','data1mobile2r','data1mobile2re')
            elseif pind==3
                data1mobile3=qYt;
                data1mobile3b=qXt;
                data1mobile3r=Xfull;
                data1mobile3re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1mobile3.mat','data1mobile3','data1mobile3b','data1mobile3r','data1mobile3re')
            elseif pind==4
                data1mobile4=qYt;
                data1mobile4b=qXt;
                data1mobile4r=Xfull;
                data1mobile4re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1mobile4.mat','data1mobile4','data1mobile4b','data1mobile4r','data1mobile4re')
            else
                data1mobile5=qYt;
                data1mobile5b=qXt;
                data1mobile5r=Xfull;
                data1mobile5re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1mobile5.mat','data1mobile5','data1mobile5b','data1mobile5r','data1mobile5re')
            end

        elseif Iter==4
            if pind==1
                data1news1=qYt;
                data1news1b=qXt;
                data1news1r=Xfull;
                data1news1re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1news1.mat','data1news1','data1news1b','data1news1r','data1news1re')
            elseif pind==2
                data1news2=qYt;
                data1news2b=qXt;
                data1news2r=Xfull;
                data1news2re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1news2.mat','data1news2','data1news2b','data1news2r','data1news2re')
            elseif pind==3
                data1news3=qYt;
                data1news3b=qXt;
                data1news3r=Xfull;
                data1news3re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1news3.mat','data1news3','data1news3b','data1news3r','data1news3re')
            elseif pind==4
                data1news4=qYt;
                data1news4b=qXt;
                data1news4r=Xfull;
                data1news4re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1news4.mat','data1news4','data1news4b','data1news4r','data1news4re')
            else
                data1news5=qYt;
                data1news5b=qXt;
                data1news5r=Xfull;
                data1news5re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1news5.mat','data1news5','data1news5b','data1news5r','data1news5re')
            end

        elseif Iter==5
            if pind==1
                data1silent1=qYt;
                data1silent1b=qXt;
                data1silent1r=Xfull;
                data1silent1re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1silent1.mat','data1silent1','data1silent1b','data1silent1r','data1silent1re')
            elseif pind==2
                data1silent2=qYt;
                data1silent2b=qXt;
                data1silent2r=Xfull;
                data1silent2re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1silent2.mat','data1silent2','data1silent2b','data1silent2r','data1silent2re')
            elseif pind==3
                data1silent3=qYt;
                data1silent3b=qXt;
                data1silent3r=Xfull;
                data1silent3re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1silent3.mat','data1silent3','data1silent3b','data1silent3r','data1silent3re')
            elseif pind==4
                data1silent4=qYt;
                data1silent4b=qXt;
                data1silent4r=Xfull;
                data1silent4re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1silent4.mat','data1silent4','data1silent4b','data1silent4r','data1silent4re')
            else
                data1silent5=qYt;
                data1silent5b=qXt;
                data1silent5r=Xfull;
                data1silent5re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1silent5.mat','data1silent5','data1silent5b','data1silent5r','data1silent5re')
            end

        else
            if pind==1
                data1suzie1=qYt;
                data1suzie1b=qXt;
                data1suzie1r=Xfull;
                data1suzie1re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1suzie1.mat','data1suzie1','data1suzie1b','data1suzie1r','data1suzie1re')
            elseif pind==2
                data1suzie2=qYt;
                data1suzie2b=qXt;
                data1suzie2r=Xfull;
                data1suzie2re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1suzie2.mat','data1suzie2','data1suzie2b','data1suzie2r','data1suzie2re')
            elseif pind==3
                data1suzie3=qYt;
                data1suzie3b=qXt;
                data1suzie3r=Xfull;
                data1suzie3re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1suzie3.mat','data1suzie3','data1suzie3b','data1suzie3r','data1suzie3re')
            elseif pind==4
                data1suzie4=qYt;
                data1suzie4b=qXt;
                data1suzie4r=Xfull;
                data1suzie4re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1suzie4.mat','data1suzie4','data1suzie4b','data1suzie4r','data1suzie4re')
            else
                data1suzie5=qYt;
                data1suzie5b=qXt;
                data1suzie5r=Xfull;
                data1suzie5re=[PSNR,FSIM,SSIM,iter_in,t1,opts.mu];
                save('data1suzie5.mat','data1suzie5','data1suzie5b','data1suzie5r','data1suzie5re')
            end

        end


    end


end
