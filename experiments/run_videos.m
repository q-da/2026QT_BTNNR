function rows=run_videos(videoIndices,rateIndices)
% Full-resolution paper settings. Optional subsets avoid launching all cases.
if nargin<1,videoIndices=1:6;end
if nargin<2,rateIndices=1:5;end
root=setup_qtbtnnr;cfg=qt_config(root,'paper');rows=table();
oldThreads=maxNumCompThreads;guard=onCleanup(@()maxNumCompThreads(oldThreads)); %#ok<NASGU>
for vi=videoIndices
    maxNumCompThreads(cfg.videoThreads(vi));
    [T,~]=qt_read_video(fullfile(root,'data',cfg.files{vi}),cfg.widths(vi),cfg.heights(vi),cfg.frames);
    for ri=rateIndices
        mask=qt_video_mask(size(T),ri);opts=qt_options(cfg.frames*cfg.mu(vi,ri),1);
        label=sprintf('%s_SR%02d',cfg.names{vi},round(100*cfg.rates(ri)));
        row=qt_run_case(T,mask,opts,fullfile(root,'results','videos',label),label);
        rows=[rows;row]; %#ok<AGROW>
        writetable(rows,fullfile(root,'results','videos','selected_runs.csv'));
    end
end
end
