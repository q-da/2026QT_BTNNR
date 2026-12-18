function run_truncation
setup_qtbtnnr(true);
for j=1:2
    root=setup_qtbtnnr;names={'strong_joint','weak_joint'};
    if ~exist(fullfile(root,'results','truncation',names{j},'COMPLETE.txt'),'file'),run_truncation_examples(j);end
end
end
