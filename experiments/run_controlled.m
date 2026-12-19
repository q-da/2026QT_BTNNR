function run_controlled(indices,withColorTests)
% Index order: Silent, News, Mobile, Container, Suzie, Bus.
if nargin<1,indices=1:6;end
if nargin<2,withColorTests=true;end
setup_qtbtnnr(true);check_mechanism;check_color_rotation;
for j=indices
    [here,~,~,~]=mechanism_setup;
    names={'silent','news','mobile','container','suzie','bus'};
    if ~exist(fullfile(here,'results',names{j},'COMPLETE.txt'),'file'),run_mechanism(j);end
    if withColorTests && ~exist(fullfile(here,'color_basis',names{j},'COMPLETE.txt'),'file'),run_color_basis(j);end
end
end
