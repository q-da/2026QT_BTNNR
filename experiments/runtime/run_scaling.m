function run_scaling
% Complete solves with the CURRENT joint-block solver, not step extrapolation.
package=setup_qtbtnnr;root=fullfile(package,'results','runtime');
for folder={'logs','results','figures'},if ~exist(fullfile(root,folder{1}),'dir'),mkdir(fullfile(root,folder{1}));end,end
if exist(fullfile(root,'COMPLETE.txt'),'file'),fprintf('Already complete.\n');return;end
oldThreads=maxNumCompThreads(4);threadGuard=onCleanup(@()maxNumCompThreads(oldThreads)); %#ok<NASGU>
set(0,'DefaultFigureVisible','off');
diary(fullfile(root,'logs','matlab_diary.log'));diaryGuard=onCleanup(@()diary('off')); %#ok<NASGU>
sizes=[32 64 128 256];repeats=3;m=20;maskSeeds=96101:96103;
a=[1 1 1]/sqrt(3);b=[1 -1 0]/sqrt(2);axis=[a;b;cross(a,b)];
rng(96100,'twister');colors=.25+.5*rand(m,3);
meta=struct('matlabVersion',version,'computer',computer,'threads',maxNumCompThreads,...
    'backend','pages','sizes',sizes,'frames',m,'repeats',repeats,'maskSeeds',maskSeeds,...
    'colorSeed',96100,'r',1,'mu',20,'outerLimit',50,'innerLimit',100,...
    'outerTolerance',1e-3,'innerTolerance',1e-4,...
    'inputFamily','u_i v_j q_t; u=.6+.4*cos(pi*(i-.5)/n)^2; v=.6+.4*sin(pi*(j-.5)/n)^2',...
    'timingScope','Portable tic/toc solver timing; no truth diagnostic in timed solve',...
    'composition','Initial and refreshed outer spectra; inner full block SVT; remainder of measured solver time');
writejson(fullfile(root,'settings.json'),meta);
save(fullfile(root,'settings.mat'),'meta','colors','axis');
for n=sizes
    u=.6+.4*cos(pi*((1:n)'-.5)/n).^2;
    v=.6+.4*sin(pi*((1:n)'-.5)/n).^2;
    spatial=u*v';T=zeros(n,n,m,4);
    for c=1:3,T(:,:,:,c+1)=spatial.*reshape(colors(:,c),1,1,m);end
    for rep=1:repeats
        name=sprintf('n%03d_rep%d',n,rep);out=fullfile(root,'results',name);
        if ~exist(out,'dir'),mkdir(out);end
        if exist(fullfile(out,'VERIFIED.txt'),'file'),fprintf('SKIP %s\n',name);continue;end
        rng(maskSeeds(rep),'twister');mask=false(n,n,m);
        for k=1:m
            selected=randperm(n*n,n*n/2);slice=false(n,n);slice(selected)=true;mask(:,:,k)=slice;
        end
        mask4=repmat(mask,[1 1 1 4]);M=T;M(~mask4)=0;
        opts=struct('axis',axis,'r',1,'mu',20,'outerLimit',50,'innerLimit',100,...
            'outerTolerance',1e-3,'innerTolerance',1e-4,'spectralBackend','pages',...
            'label',name,'verbose',false,'resume',true,...
            'checkpointFile',fullfile(out,'checkpoint.mat'),...
            'progressFile',fullfile(root,'current_progress.json'),'expectedOuter',[]);
        writejson(fullfile(root,'current_case.json'),struct('caseName',name,'size',n,'replicate',rep,'phase','warmup'));
        % Warm the exact operations at this size; no warm-up is used as a result.
        warm=opts;warm.outerLimit=1;warm.innerLimit=1;warm.verbose=false;
        warm.expectedOuter=[];warm.resume=false;warm.checkpointFile='';warm.progressFile='';
        qt_complete_fast(M,mask,warm,[]);
        writejson(fullfile(root,'current_case.json'),struct('caseName',name,'size',n,'replicate',rep,'phase','formal'));
        fprintf('FORMAL START %s, threads %d, %s\n',name,maxNumCompThreads,datestr(now,30));
        wall=tic;
        [X,history,profile]=qt_complete_fast(M,mask,opts,[]);
        sessionSeconds=toc(wall);
        observedResidual=norm(X(mask4)-T(mask4));assert(observedResidual==0);
        relativeError=norm(X(:)-T(:))/norm(T(:));
        missing4=repmat(~mask,[1 1 1 4]);D=X-T;D(:,:,:,1)=0;
        missingMSE=sum(D(missing4).^2)/(3*nnz(~mask));missingPSNR=-10*log10(missingMSE);
        outerSeconds=profile.headSeconds+profile.valueSeconds;
        innerSeconds=profile.proxSeconds;
        otherSeconds=profile.totalSeconds-outerSeconds-innerSeconds;
        assert(otherSeconds>=-1e-5,'Component clocks exceed solver total.');
        otherSeconds=max(0,otherSeconds);
        assert(profile.outerIterations<=50&&profile.updates<=5000);
        row=table(n,rep,maskSeeds(rep),4,string('pages'),profile.totalSeconds,sessionSeconds,...
            outerSeconds,innerSeconds,otherSeconds,profile.projectionSeconds,...
            profile.outerIterations,profile.updates,observedResidual,relativeError,missingPSNR,...
            'VariableNames',{'SpatialSize','Replicate','MaskSeed','Threads','Backend','SolverSeconds','SessionSeconds',...
            'OuterSpectralSeconds','InnerSpectralSeconds','OtherSeconds','ProjectionSeconds',...
            'OuterIterations','TotalInnerIterations','ObservedResidual','RelativeQuaternionError','MissingRGB_PSNR'});
        writetable(row,fullfile(out,'timing.csv'));
        writetable(array2table(history.inner,'VariableNames',history.innerColumns),fullfile(out,'inner_history.csv'));
        writetable(array2table(history.outer,'VariableNames',history.outerColumns),fullfile(out,'outer_history.csv'));
        save(fullfile(out,'result.mat'),'T','M','X','mask','opts','profile','history','row','u','v','colors','-v7.3');
        fid=fopen(fullfile(out,'VERIFIED.txt'),'w');fprintf(fid,'Complete solve; exact observation consistency; %s\n',datestr(now,30));fclose(fid);
        refresh_summary(root,sizes,repeats);
        fprintf('VERIFIED %s: %.6f s, outer %d, inner %d, relative error %.4g\n',name,profile.totalSeconds,profile.outerIterations,profile.updates,relativeError);
        clear X M mask4 missing4 D history profile;
    end
    clear T;
end
refresh_summary(root,sizes,repeats);
results=readtable(fullfile(root,'all_runs.csv'));assert(height(results)==numel(sizes)*repeats);
make_scaling_figures;
writejson(fullfile(root,'current_case.json'),struct('phase','complete','cases',height(results)));
fid=fopen(fullfile(root,'COMPLETE.txt'),'w');fprintf(fid,'12 verified complete solves and four-format figures, %s\n',datestr(now,30));fclose(fid);
fprintf('SCALING EXPERIMENT COMPLETE.\n');
end

function refresh_summary(root,sizes,repeats)
all=[];
for n=sizes,for rep=1:repeats
    f=fullfile(root,'results',sprintf('n%03d_rep%d',n,rep),'timing.csv');
    marker=fullfile(fileparts(f),'VERIFIED.txt');
    if exist(f,'file')&&exist(marker,'file')
        entry=readtable(f);
        if isempty(all),all=entry;else,all=[all;entry];end %#ok<AGROW>
    end
end,end
if isempty(all),return;end
writetable(all,fullfile(root,'all_runs.csv'));
rows={};
for n=sizes
    g=all(all.SpatialSize==n,:);if isempty(g),continue;end
    rows(end+1,:)={n,height(g),median(g.SolverSeconds),mean(g.SolverSeconds),min(g.SolverSeconds),max(g.SolverSeconds),...
        mean(g.OuterSpectralSeconds),mean(g.InnerSpectralSeconds),mean(g.OtherSeconds),...
        median(g.OuterIterations),median(g.TotalInnerIterations),max(g.ObservedResidual)}; %#ok<AGROW>
end
summary=cell2table(rows,'VariableNames',{'SpatialSize','CompletedReplicates','MedianSolverSeconds','MeanSolverSeconds',...
    'MinSolverSeconds','MaxSolverSeconds','MeanOuterSpectralSeconds','MeanInnerSpectralSeconds','MeanOtherSeconds',...
    'MedianOuterIterations','MedianTotalInnerIterations','MaxObservedResidual'});
writetable(summary,fullfile(root,'size_summary.csv'));
end

function writejson(path,value)
fid=fopen(path,'w','n','UTF-8');assert(fid~=-1);fprintf(fid,'%s',jsonencode(value));fclose(fid);
end
