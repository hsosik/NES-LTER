function d = gmm_cache_folder(x)
% function d = gmm_cache_folder(x)
% Folder for the assign_class_v2 fit cache (cfg.gmm_cache_dir) from the gmm_cache
% argument of the hold-out scripts: omitted, empty or false -> '' (no cache);
% true -> fullfile(tempdir, 'attune_gmm_cache'); text -> that folder. Prints the
% folder when there is one. One folder can serve every script and classifier
% version: the cache key covers everything the fit depends on (README 'Fit cache
% for test runs'); delete the folder after a change to the fitgmdist call itself.
%
% Dec 2026, classifier redesign (development runs)

if nargin < 1 || isempty(x) || isequal(x, false)
    d = '';
elseif isequal(x, true)
    d = fullfile(tempdir, 'attune_gmm_cache');
else
    d = char(x);
end
if ~isempty(d), fprintf('fit cache: %s\n', d); end
end
