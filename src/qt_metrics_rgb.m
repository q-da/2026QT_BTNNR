function metrics=qt_metrics_rgb(X,T,mask)
% RGB PSNR, mean per-channel SSIM, FSIM and FSIMc in the [0,1] scale.
if size(mask,4)==1,mask=repmat(mask,[1 1 1 4]);end
D=X(:,:,:,2:4)-T(:,:,:,2:4);missing=~mask(:,:,:,2:4);
metrics.RGB_PSNR=-10*log10(mean(D.^2,'all'));
metrics.MissingRGB_PSNR=-10*log10(mean(D(missing).^2));
metrics.ObservedResidual=norm(X(mask)-T(mask));
metrics.ScalarRMS=sqrt(mean(X(:,:,:,1).^2,'all'));
metrics.FramePSNR=zeros(size(X,3),1);metrics.FrameSSIM=metrics.FramePSNR;
metrics.FrameFSIM=metrics.FramePSNR;metrics.FrameFSIMc=metrics.FramePSNR;
for k=1:size(X,3)
 A=reshape(X(:,:,k,2:4),size(X,1),size(X,2),3);
 B=reshape(T(:,:,k,2:4),size(T,1),size(T,2),3);
 metrics.FramePSNR(k)=-10*log10(mean((A-B).^2,'all'));
 ss=zeros(1,3);for c=1:3,ss(c)=ssim(A(:,:,c),B(:,:,c),'DynamicRange',1);end
 metrics.FrameSSIM(k)=mean(ss);
 [metrics.FrameFSIM(k),metrics.FrameFSIMc(k)]=FeatureSIM(B*255,A*255);
end
metrics.RGB_SSIM=mean(metrics.FrameSSIM);metrics.RGB_FSIM=mean(metrics.FrameFSIM);
metrics.RGB_FSIMc=mean(metrics.FrameFSIMc);
end
