function rows=run_sensitivity(kind,videoIndices)
% mu: News/Silent/Suzie, four settings each; rank: six videos, r=1:5.
if nargin<1,kind='rank';end
if nargin<2
    if strcmp(kind,'mu'),videoIndices=[4 5 6];else,videoIndices=1:6;end
end
assert(any(strcmp(kind,{'mu','rank'})));
root=setup_qtbtnnr;cfg=qt_config(root,'paper');rows=table();
oldThreads=maxNumCompThreads;guard=onCleanup(@()maxNumCompThreads(oldThreads)); %#ok<NASGU>
for vi=videoIndices
    maxNumCompThreads(cfg.videoThreads(vi));
    [T,~]=qt_read_video(fullfile(root,'data',cfg.files{vi}),cfg.widths(vi),cfg.heights(vi),20);
    mask=qt_video_mask(size(T),5);
    if strcmp(kind,'mu')
        assert(ismember(vi,[4 5 6]));
        if vi==5,grid=[1 1.5 2 2.5];else,grid=[.5 1 1.5 2];end
    else,grid=1:5;end
    for value=grid
        if strcmp(kind,'mu'),opts=qt_options(20*value,1);
        else,opts=qt_options(20*cfg.mu(vi,5),value);end
        label=sprintf('%s_%s%s',cfg.names{vi},kind,strrep(num2str(value),'.','p'));
        row=qt_run_case(T,mask,opts,fullfile(root,'results','sensitivity',kind,label),label);
        rows=[rows;row]; %#ok<AGROW>
        writetable(rows,fullfile(root,'results','sensitivity',kind,'selected_runs.csv'));
    end
end
end
