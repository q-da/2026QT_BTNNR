function rows=run_objects(doValidation,rates)
% COIL100 object 1. mu values below are already in the paper's model scale.
if nargin<1,doValidation=false;end
if nargin<2,rates=[.5 .4 .3];end
root=setup_qtbtnnr;T=qt_read_coil(root);rows=table();
oldThreads=maxNumCompThreads(4);guard=onCleanup(@()maxNumCompThreads(oldThreads)); %#ok<NASGU>
pairs=[4 7.2;5 10.8;6 12.6];
for rate=rates
    split=load(fullfile(root,'reproducibility',sprintf('coil_SR%02d_split.mat',round(100*rate))));
    mask=split.observed;out=fullfile(root,'results','objects',sprintf('SR%02d',round(100*rate)));
    if ~exist(out,'dir'),mkdir(out);end
    if doValidation
        scores=zeros(3,3);M=T;training4=repmat(split.training,[1 1 1 4]);M(~training4)=0;
        val3=repmat(split.validation,[1 1 1 3]);
        for j=1:3
            opts=qt_options(pairs(j,2),pairs(j,1));
            [X,history,profile]=qt_complete_fast(M,split.training,opts);
            D=X(:,:,:,2:4)-T(:,:,:,2:4);scores(j,:)=[pairs(j,:) mean(D(val3).^2)];
            save(fullfile(out,sprintf('validation_r%d.mat',pairs(j,1))),'X','history','profile','opts');
        end
        scoreTable=array2table(scores,'VariableNames',{'Rank','MuModel','ValidationMSE'});
        writetable(scoreTable,fullfile(out,'validation_scores.csv'));
        [~,best]=min(scores(:,3));r=pairs(best,1);mu=pairs(best,2);
    elseif rate==.3,r=4;mu=7.2;
    else,r=6;mu=12.6;end
    opts=qt_options(mu,r);label=sprintf('coil_SR%02d_r%d',round(rate*100),r);
    row=qt_run_case(T,mask,opts,fullfile(out,label),label);rows=[rows;row]; %#ok<AGROW>
end
writetable(rows,fullfile(root,'results','objects','selected_runs.csv'));
end
