function mask=qt_video_mask(sz,rateIndex)
% Match the paper's regenerated RGB-shared masks: per-video Twister seed 0.
rates=[.1 .2 .3 .4 .5];rng(0,'twister');
for j=1:rateIndex,mask=rand(sz(1:3))<rates(j);end
end
