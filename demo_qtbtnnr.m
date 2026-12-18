function demo_qtbtnnr
% Self-contained demonstration: MATLAB only, no dataset or QTFM required.
root=setup_qtbtnnr;rng(17,'twister');h=16;w=20;m=6;
u=.6+.4*cos(pi*((1:h)'-.5)/h).^2;v=.6+.4*sin(pi*((1:w)'-.5)/w).^2;
colors=.25+.5*rand(m,3);T=zeros(h,w,m,4);
for c=1:3,T(:,:,:,c+1)=(u*v').*reshape(colors(:,c),1,1,m);end
mask=rand(h,w,m)<.5;mask4=repmat(mask,[1 1 1 4]);M=T;M(~mask4)=0;
opts=qt_options(20,1);opts.outerLimit=5;opts.innerLimit=20;
[X,history,profile]=qt_complete_fast(M,mask,opts,T);
assert(isequal(X(mask4),T(mask4)));
out=fullfile(root,'results','demo');if ~exist(out,'dir'),mkdir(out);end
save(fullfile(out,'result.mat'),'T','X','mask','opts','history','profile');
D=X(:,:,:,2:4)-T(:,:,:,2:4);missing=repmat(~mask,[1 1 1 3]);
fprintf('Missing RGB PSNR: %.4f dB; outer %d; total inner %d\n',...
    -10*log10(mean(D(missing).^2)),profile.outerIterations,profile.updates);
f=figure('Visible','off','Color','w');tiledlayout(1,3,'Padding','compact');
images={T,M,X};titles={'Original','Observed','QT-BTNNR'};
for j=1:3,nexttile;image(min(1,max(0,reshape(images{j}(:,:,3,2:4),h,w,3))));axis image off;title(titles{j});end
savefig(f,fullfile(out,'demo.fig'));exportgraphics(f,fullfile(out,'demo.png'),'Resolution',180);close(f);
end
