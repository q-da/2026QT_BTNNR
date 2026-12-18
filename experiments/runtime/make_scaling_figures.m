function make_scaling_figures
package=setup_qtbtnnr;root=fullfile(package,'results','runtime');data=readtable(fullfile(root,'size_summary.csv'));
assert(height(data)==4&&all(data.CompletedReplicates==3));
large=data(data.SpatialSize==256,:);
seconds=[large.MeanOuterSpectralSeconds large.MeanInnerSpectralSeconds large.MeanOtherSeconds];
fraction=100*seconds/sum(seconds);labels={'Outer block spectra','Inner block shrinkage','Other operations'};
colors=[.22 .48 .72;.91 .49 .18;.42 .66 .40];
f=figure('Color','w','Units','centimeters','Position',[2 2 18 8.5],'Visible','off');
ax=axes(f,'Position',[.07 .57 .39 .27]);
b=barh(ax,1,fraction,'stacked','BarWidth',.55);hold(ax,'on');
for k=1:3,b(k).FaceColor=colors(k,:);end
xlim(ax,[0 100]);ylim(ax,[.6 1.4]);set(ax,'YTick',[],'FontName','Times New Roman','FontSize',9);
xlabel(ax,'Share of solver time (%)');title(ax,'(a) Time composition, n = 256','FontWeight','normal');
set(ax,'Box','on','Layer','top','LineWidth',.75,'XColor','k','YColor','k');
for k=1:3
    annotation(f,'rectangle',[.075 .41-(k-1)*.085 .018 .035],'FaceColor',colors(k,:),'EdgeColor','none');
    annotation(f,'textbox',[.103 .395-(k-1)*.085 .365 .06],...
        'String',sprintf('%s: %.2f s (%.1f%%)',labels{k},seconds(k),fraction(k)),...
        'LineStyle','none','FontName','Times New Roman','FontSize',8.5,'Interpreter','none');
end
ax2=axes(f,'Position',[.59 .23 .38 .61]);
y=data.MedianSolverSeconds;lo=y-data.MinSolverSeconds;hi=data.MaxSolverSeconds-y;
errorbar(ax2,data.SpatialSize,y,lo,hi,'o-','Color',colors(1,:),'MarkerFaceColor',colors(1,:),...
    'LineWidth',1.2,'CapSize',6);grid(ax2,'on');
set(ax2,'XScale','log','YScale','log','XTick',data.SpatialSize,'XTickLabel',string(data.SpatialSize),...
    'FontName','Times New Roman','FontSize',9,'Box','on','Layer','top','LineWidth',.75,'XColor','k','YColor','k');
xlim(ax2,[27 305]);xlabel(ax2,'Spatial size n');ylabel(ax2,'Full solver time (s)');
ylim(ax2,[min(data.MinSolverSeconds)*.65 max(data.MaxSolverSeconds)*1.8]);
for k=1:height(data)
    xpos=data.SpatialSize(k)*1.08;align='left';
    if k==height(data),xpos=data.SpatialSize(k)*.96;align='right';end
    text(ax2,xpos,y(k)*1.25,sprintf('%.2f',y(k)),'FontName','Times New Roman',...
        'FontSize',8,'HorizontalAlignment',align,'VerticalAlignment','bottom');
end
title(ax2,'(b) Time versus spatial size','FontWeight','normal');
annotation(f,'textbox',[.56 .015 .43 .1],'String','Median of three masks; bars show the range.',...
    'LineStyle','none','FontName','Times New Roman','FontSize',8,'HorizontalAlignment','center');
name=fullfile(root,'figures','jointblock_runtime_scaling');
savefig(f,[name '.fig']);exportgraphics(f,[name '.png'],'Resolution',300);
exportgraphics(f,[name '.pdf'],'ContentType','vector');print(f,[name '.eps'],'-depsc','-painters');
save(fullfile(root,'figures','figure_data.mat'),'data','seconds','fraction','labels');close(f);
composition=table(string(labels'),seconds',fraction','VariableNames',{'Component','MeanSeconds','Percentage'});
writetable(composition,fullfile(root,'composition_n256.csv'));
fid=fopen(fullfile(root,'FIGURES_READY.txt'),'w');
fprintf(fid,'Four-format figures generated from 12 measured runs, %s\n',datestr(now,30));fclose(fid);
end
