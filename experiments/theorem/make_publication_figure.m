function make_publication_figure
root=setup_qtbtnnr;work=fullfile(root,'results','theorem');
data=load(fullfile(work,'results','complete_experiment.mat'),'masks','singulars','summary');
names={'Distributed','Missing row','Missing frame'};
f=figure('Visible','off','Color','w','Position',[100 100 1100 560]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
for c=1:3
    nexttile(2*c-1);panel=[];
    for t=1:4,panel=[panel data.masks(:,:,t,c)];end %#ok<AGROW>
    imagesc(panel,[0 1]);daspect([1 1 1]);
    set(gca,'XTick',[3 8 13 18],'XTickLabel',{'1','2','3','4'},'YTick',1:4);
    for x=[5.5 10.5 15.5],xline(x,'Color',[.5 .5 .5]);end
    title(names{c});xlabel('Frame');ylabel('Row');
end
colormap(gray);nexttile(2,[3 1]);hold on;
for c=1:3
    semilogy(1:numel(data.singulars{c}),max(data.singulars{c},1e-18),...
        'LineWidth',1.5,'DisplayName',names{c});
end
set(gca,'YScale','log','Box','on','Layer','top','LineWidth',.75);
yline(max(data.summary.RankTolerance),'k--','DisplayName','Rank tolerance');
grid on;xlabel('Singular value index');ylabel('Singular value');legend('Location','southwest');
base=fullfile(work,'figures','theorem1_masks_and_condition');
savefig(f,[base '.fig']);exportgraphics(f,[base '.png'],'Resolution',240);
exportgraphics(f,[base '.eps'],'ContentType','vector');exportgraphics(f,[base '.pdf'],'ContentType','vector');
close(f);fprintf('PUBLICATION FIGURE EXPORTED\n');
end
