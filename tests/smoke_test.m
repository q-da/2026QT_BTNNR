function report=smoke_test
% Check odd/even lengths, scalar/RGB components, exact observations, literal
% versus optimized recurrence, zero-threshold identity and QTFM agreement.
root=setup_qtbtnnr;rng(18,'twister');rows={};
for m=[1 5 6]
    T=randn(5,6,m,4);mask=rand(5,6,m)<.5;mask4=repmat(mask,[1 1 1 4]);M=T;M(~mask4)=0;
    opts=qt_options(12,1);opts.outerLimit=2;opts.innerLimit=3;
    opts.outerTolerance=-1;opts.innerTolerance=-1;
    [X,h]=qt_complete_fast(M,mask,opts,T);[Y,~]=qt_complete(M,mask,opts,T);
    recurrenceError=norm(X(:)-Y(:))/max(1,norm(Y(:)));assert(recurrenceError<1e-10);
    assert(isequal(X(mask4),T(mask4))&&size(h.inner,1)==6);
    [A,B]=qt_fast_basis(T,opts.axis);p=struct('r',1,'tau',0,'backend','pages');
    [C,D]=qt_fast_spectra(A,B,'prox',p);Z=qt_fast_unbasis(C,D,opts.axis);
    zeroThresholdError=norm(Z(:)-T(:))/norm(T(:));assert(zeroThresholdError<1e-11);
    rows(end+1,:)={m,recurrenceError,zeroThresholdError}; %#ok<AGROW>
end
report=array2table(cell2mat(rows),'VariableNames',{'Frames','RecurrenceError','ZeroThresholdError'});
setup_qtbtnnr(true);[~,~,~,ax]=mechanism_setup;
for m=[1 5 6]
    T=randn(5,6,m,4);Q=quaternion(T(:,:,:,1),T(:,:,:,2),T(:,:,:,3),T(:,:,:,4));
    opts=qt_options;[A,B]=qt_fast_basis(T,opts.axis);p=struct('r',1,'tau',.4,'backend','pages');
    [C,D,info]=qt_fast_spectra(A,B,'head',p);head=qt_fast_unbasis(C,D,opts.axis);
    headQ=r2_block_ops('head',Q,1,ax);headRef=cat(4,s(headQ),x(headQ),y(headQ),z(headQ));
    assert(norm(head(:)-headRef(:))/max(1,norm(headRef(:)))<1e-10);
    [C,D]=qt_fast_spectra(A,B,'prox',p);prox=qt_fast_unbasis(C,D,opts.axis);
    proxQ=r2_block_ops('shrink',Q,.4,Inf,ax);proxRef=cat(4,s(proxQ),x(proxQ),y(proxQ),z(proxQ));
    assert(norm(prox(:)-proxRef(:))/max(1,norm(proxRef(:)))<1e-10);
    assert(abs(info.tail-r2_block_ops('objective',Q,1,ax))<1e-9);
end
out=fullfile(root,'results','tests');if ~exist(out,'dir'),mkdir(out);end
writetable(report,fullfile(out,'smoke_test.csv'));disp(report);fprintf('SMOKE TEST PASSED\n');
end
