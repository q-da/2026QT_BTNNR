function check_source_files
% Report MATLAB Code Analyzer syntax errors in project code, not vendor files.
root=setup_qtbtnnr;
folders={root,fullfile(root,'src'),fullfile(root,'experiments'),fullfile(root,'tests')};
files=dir(fullfile(root,'experiments','**','*.m'));
for j=1:numel(folders),files=[files;dir(fullfile(folders{j},'*.m'))];end %#ok<AGROW>
names=unique(fullfile({files.folder},{files.name}));
failures={};
for j=1:numel(names)
    notes=checkcode(names{j},'-id');
    for k=1:numel(notes)
        if strcmp(notes(k).id,'PARSE') || startsWith(notes(k).id,'SYNER')
            failures(end+1,:)={names{j},notes(k).line,notes(k).message}; %#ok<AGROW>
        end
    end
end
assert(isempty(failures),'MATLAB parser errors found.');
fprintf('Checked %d project MATLAB files for parser errors.\n',numel(names));
end
