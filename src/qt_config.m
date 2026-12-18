function cfg=qt_config(root,profile)
% User-confirmed 2026-12-11: outer 50, inner 100; common RGB observations.
cfg.root=root;cfg.profile=profile;
cfg.names={'bus','container','mobile','news','silent','suzie'};
cfg.files={'bus_cif.yuv','container_qcif.yuv','mobile_qcif.yuv','news_qcif.yuv','silent_qcif.yuv','suzie_qcif.yuv'};
cfg.widths=[352 176 176 176 176 176];cfg.heights=[288 144 144 144 144 144];
cfg.frames=20;cfg.rates=[.1 .2 .3 .4 .5];
cfg.mu=[.2 .2 .3 .3 .3;.1 .8 1 1 1;.5 .5 .1 .1 .1;.5 .8 1 1 2;.5 1 1 1 2.5;.5 .8 1 1 2];
cfg.r=1;cfg.outerLimit=50;cfg.innerLimit=100;
cfg.outerTolerance=1e-3;cfg.innerTolerance=1e-4;
cfg.rho=1.15;cfg.maxMu=1e10;cfg.updateMu=false;
cfg.muConvention='code_scale';cfg.resume=true;
cfg.svdBackend='pages';
% rho/maxMu are recorded for traceability; original update is commented out.
cfg.maskPolicy='shared_rgb';cfg.seed=0;cfg.pixelRange=[0 1];
a=[1 1 1]/sqrt(3);b=[1 -1 0]/sqrt(2);cfg.axis=[a;b;cross(a,b)];
cfg.verbose=true;cfg.exportFrames=true;cfg.exportEPS=true;cfg.threads=4;
cfg.videoThreads=[8 4 4 4 4 4];
if strcmp(profile,'diagnostic')
 cfg.outerLimit=2;cfg.innerLimit=3;cfg.exportFrames=false;
elseif strcmp(profile,'original_debug')
 cfg.outerLimit=1;cfg.innerLimit=1;
elseif ~strcmp(profile,'paper'),error('Unknown profile');end
end
