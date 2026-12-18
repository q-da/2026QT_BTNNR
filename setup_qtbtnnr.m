function root=setup_qtbtnnr(withQTFM)
% Set paths relative to this file. Call with true for controlled experiments.
if nargin<1,withQTFM=false;end
root=fileparts(mfilename('fullpath'));
addpath(root,fullfile(root,'src'),fullfile(root,'experiments'),fullfile(root,'tests'));
addpath(fullfile(root,'third_party','fsim'));
for folder={'controlled','truncation','theorem','runtime'}
    addpath(fullfile(root,'experiments',folder{1}));
end
if withQTFM,addpath(fullfile(root,'third_party','qtfm'));end
end
