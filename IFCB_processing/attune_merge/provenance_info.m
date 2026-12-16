function p = provenance_info(cfg, input_files)
% function p = provenance_info(cfg, input_files)
% Record of what made an output: time, code commit (and whether this folder
% had uncommitted changes), MATLAB version, the config and the input files
% (cellstr of paths) with size and modification date.

here = fileparts(mfilename('fullpath'));
p.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
[s, h] = system(sprintf('git -C "%s" rev-parse HEAD', here));
if s == 0, p.code_commit = strtrim(h); else, p.code_commit = 'unknown'; end
[s, d] = system(sprintf('git -C "%s" status --porcelain -- .', here));
p.code_dirty = s ~= 0 || ~isempty(strtrim(d));
p.code_folder = here;
p.matlab = version;
p.cfg = cfg;
if nargin < 2, input_files = {}; end
input_files = cellstr(input_files(:));
bytes = nan(numel(input_files), 1); modified = strings(numel(input_files), 1);
for k = 1:numel(input_files)
    f = dir(input_files{k});
    if isscalar(f)
        bytes(k) = f.bytes;
        modified(k) = string(datetime(f.datenum, 'ConvertFrom', 'datenum', 'Format', 'yyyy-MM-dd HH:mm:ss'));
    end
end
p.inputs = table(string(input_files), bytes, modified, 'VariableNames', {'file' 'bytes' 'modified'});
end
