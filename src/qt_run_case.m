function row=qt_run_case(T,mask,opts,out,label)
% Save the input mask, options, full iterate histories and editable figures.
if ~exist(out,'dir'),mkdir(out);end
if exist(fullfile(out,'COMPLETE.txt'),'file')
    a=load(fullfile(out,'result.mat'),'opts','mask');
    assert(isequal(a.mask,mask)&&a.opts.r==opts.r&&a.opts.mu==opts.mu,...
        'Saved case uses different parameters. Choose a different output folder.');
    row=readtable(fullfile(out,'summary.csv'));return;
end
mask4=repmat(mask,[1 1 1 4]);M=T;M(~mask4)=0;
save(fullfile(out,'inputs.mat'),'mask','opts','-v7');
[X,history,profile]=qt_complete_fast(M,mask,opts,T);
metrics=qt_metrics_rgb(X,T,mask);assert(metrics.ObservedResidual==0);
row=table(string(label),opts.r,opts.mu,profile.outerIterations,profile.updates,...
    profile.totalSeconds,metrics.RGB_PSNR,metrics.RGB_FSIM,metrics.RGB_SSIM,...
    metrics.MissingRGB_PSNR,metrics.ObservedResidual,...
    'VariableNames',{'Case','Rank','MuModel','Outer','TotalInner','Seconds',...
    'RGB_PSNR','RGB_FSIM','RGB_SSIM','MissingRGB_PSNR','ObservedResidual'});
save(fullfile(out,'result.mat'),'X','mask','opts','history','profile','metrics','-v7.3');
writetable(row,fullfile(out,'summary.csv'));
writetable(array2table(history.inner,'VariableNames',history.innerColumns),fullfile(out,'inner_history.csv'));
writetable(array2table(history.outer,'VariableNames',history.outerColumns),fullfile(out,'outer_history.csv'));
qt_export_figures(X,T,mask,history,metrics,fullfile(out,'figures'),label,opts);
fid=fopen(fullfile(out,'COMPLETE.txt'),'w');fprintf(fid,'Complete %s\n',datestr(now,30));fclose(fid);
disp(row);
end
