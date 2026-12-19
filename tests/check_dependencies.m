function products=check_dependencies
root=setup_qtbtnnr;entries={fullfile(root,'demo_qtbtnnr.m'),fullfile(root,'experiments','run_videos.m'),...
    fullfile(root,'experiments','run_objects.m'),fullfile(root,'experiments','run_runtime.m')};
[files,products]=matlab.codetools.requiredFilesAndProducts(entries);
disp(struct2table(products));
out=fullfile(root,'results','tests');if ~exist(out,'dir'),mkdir(out);end
save(fullfile(out,'dependencies.mat'),'files','products');
% Exercise the metric toolbox too; a path inventory alone cannot check it.
rng(19,'twister');T=zeros(24,32,2,4);T(:,:,:,2:4)=rand(24,32,2,3);
metrics=qt_metrics_rgb(T,T,true(24,32,2));
assert(abs(metrics.RGB_SSIM-1)<1e-12&&abs(metrics.RGB_FSIM-1)<1e-12);
save(fullfile(out,'metric_check.mat'),'metrics');
fprintf('SSIM and FSIM dependency checks passed.\n');
end
