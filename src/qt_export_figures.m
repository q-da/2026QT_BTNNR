function qt_export_figures(X,T,mask,history,metrics,out,name,opts)
if ~exist(out,'dir'),mkdir(out);end
if size(mask,4)==1,mask=repmat(mask,[1 1 1 4]);end
shown=unique([1,min(10,size(T,3)),size(T,3)]);
for k=1:size(T,3)
 A=rgb(X,k);B=rgb(T,k);observed=B.*reshape(mask(:,:,k,2:4),size(T,1),size(T,2),3);
 if opts.exportFrames,imwrite(clip(A),fullfile(out,sprintf('%s_recovered_frame%02d.png',name,k)));end
 if ~ismember(k,shown),continue;end
 f=figure('Visible','off','Color','w','Position',[50 50 1200 340]);
 tiledlayout(f,1,4,'Padding','compact','TileSpacing','compact');
 nexttile;imshow(clip(B));title('Original');
 nexttile;imshow(clip(observed));title('Observed (shared RGB mask)');
 nexttile;imshow(clip(A));title(sprintf('QT-BTNNR, %.2f dB',metrics.FramePSNR(k)));
 nexttile;imagesc(sqrt(mean((A-B).^2,3)));axis image off;colorbar;title('RGB error');
 saveall(f,fullfile(out,sprintf('%s_panel_frame%02d',name,k)),opts.exportEPS);close(f);
 f=figure('Visible','off','Color','w','Position',[50 50 560 450]);
 imshow(clip(A));axis image off;
 saveall(f,fullfile(out,sprintf('%s_recovery_frame%02d',name,k)),opts.exportEPS);close(f);
end
f=figure('Visible','off','Color','w','Position',[50 50 760 440]);
n=size(history.inner,1);markers=unique(round(linspace(max(1,ceil(.02*n)),n,min(25,n))));
plot(history.inner(:,3),history.inner(:,8),'o-','LineWidth',1.4,...
    'MarkerFaceColor','none','MarkerIndices',markers);
xlabel('Cumulative inner updates');ylabel('Relative reconstruction error');grid on;box on;
saveall(f,fullfile(out,[name '_inner_error']),opts.exportEPS);close(f);
f=figure('Visible','off','Color','w','Position',[50 50 760 440]);
semilogy(history.inner(:,3),max(history.inner(:,5),realmin),'LineWidth',1.4);
xlabel('Inner update');ylabel('Relative iterate change');grid on;
saveall(f,fullfile(out,[name '_iterate_change']),opts.exportEPS);close(f);
f=figure('Visible','off','Color','w','Position',[50 50 760 440]);
plot(history.outer(:,1),history.outer(:,3),'o-','LineWidth',1.4);
xlabel('Outer iteration');ylabel('Joint block tail objective');grid on;box on;
saveall(f,fullfile(out,[name '_outer_objective']),opts.exportEPS);close(f);
f=figure('Visible','off','Color','w','Position',[50 50 760 440]);
semilogy(history.outer(:,1),max(history.outer(:,4),realmin),'o-','LineWidth',1.4);
xlabel('Outer iteration');ylabel('Absolute outer iterate change');grid on;
saveall(f,fullfile(out,[name '_outer_change']),opts.exportEPS);close(f);
end
function A=rgb(T,k),A=reshape(T(:,:,k,2:4),size(T,1),size(T,2),3);end
function A=clip(A),A=min(max(A,0),1);end
function saveall(f,base,epsToo)
savefig(f,[base '.fig']);exportgraphics(f,[base '.png'],'Resolution',220);
if epsToo,print(f,[base '.eps'],'-depsc2','-r220');end
end
