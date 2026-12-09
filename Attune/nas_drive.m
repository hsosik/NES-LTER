function out = nas_drive(action, varargin)
% function out = nas_drive(action, ...)
% Where the lab NAS is: the drive letter this computer maps the Lab_data share to
% (default Z), and the share behind that letter (e.g. \\sosiknas2\Lab_data). The
% letter is a MATLAB preference (group 'attune', name 'nas_drive') so it carries over
% to later sessions. process_cruise, the cruise console and the dashboard read and
% write under nas_drive('root'), the share the letter is mapped to; messages and the
% console show paths on the drive letter (review pages save decisions only when
% opened from the mapped drive).
%
%   L = nas_drive()                 the letter, e.g. 'Z'
%   L = nas_drive('set', L)         store a new letter (A-Z; 'Z:' and 'Z:\' accepted)
%   s = nas_drive('share')          the share the letter is mapped to (net use), e.g.
%                                   '\\sosiknas2\Lab_data'. Kept as preference
%                                   'nas_share' for when the letter is not mapped (then
%                                   that is used, with a warning; default
%                                   \\sosiknas2\Lab_data)
%   r = nas_drive('root')           <share>\Attune\cruise_data\ (folder of cruise folders)
%   p = nas_drive('unc', f)         f on the current share: a \\sosiknas<n>\Lab_data\ or
%                                   <L>:\ prefix becomes <share>\ (paths written for
%                                   another NAS, e.g. in attune_cruise_settings.csv)
%   p = nas_drive('path', f)        f on the drive letter: a \\sosiknas<n>\Lab_data\ or
%                                   <share>\ prefix becomes L:\ (for display)
%   p = nas_drive('path', f, L)     the same with a given letter
%
% Nov 2026, cruise console; Dec 2026: share and root (NAS moved to sosiknas2)

persistent share_cache
if nargin < 1 || isempty(action), action = 'get'; end
switch lower(char(action))
    case 'get'
        out = 'Z';
        if ispref('attune', 'nas_drive')
            L = getpref('attune', 'nas_drive');
            if ischar(L) && isscalar(L) && isletter(L), out = upper(L); end
        end
    case 'set'
        L = upper(regexprep(strtrim(char(varargin{1})), '[:\\/]+$', ''));
        if ~isscalar(L) || ~isletter(L)
            error('nas_drive:letter', 'drive letter must be one letter A-Z, not "%s"', char(varargin{1}))
        end
        setpref('attune', 'nas_drive', L);
        share_cache = [];
        out = L;
    case 'share'
        L = nas_drive();
        if ~isempty(share_cache) && strcmp(share_cache{1}, L), out = share_cache{2}; return, end
        out = '';
        [st, txt] = system(sprintf('net use %s:', L));
        tok = regexp(txt, 'Remote name\s+(\\\\\S+)', 'tokens', 'once');
        if st == 0 && ~isempty(tok)
            out = regexprep(tok{1}, '\\+$', '');
            if ~ispref('attune', 'nas_share') || ~strcmp(getpref('attune', 'nas_share'), out)
                setpref('attune', 'nas_share', out);
            end
        elseif ispref('attune', 'nas_share')
            out = getpref('attune', 'nas_share');
            warning('nas_drive:notMapped', 'drive %s: is not mapped; using the last share it was mapped to, %s', L, out)
        else
            out = [char([92 92]) 'sosiknas2\Lab_data'];
            warning('nas_drive:notMapped', 'drive %s: is not mapped; using %s', L, out)
        end
        share_cache = {L, out};
    case 'root'
        out = [nas_drive('share') '\Attune\cruise_data\'];
    case 'unc'
        f = char(varargin{1});
        n = prefix_len(f, nas_drive());
        if n > 0, f = [nas_drive('share') '\' f(n+1:end)]; end
        out = f;
    case 'path'
        f = char(varargin{1});
        if numel(varargin) > 1, L = char(varargin{2}); else, L = nas_drive(); end
        n = prefix_len(f, '');
        if n == 0 && ~isempty(share_cache) % the current share, whatever its name
            s = [share_cache{2} '\'];
            if strncmpi(f, s, numel(s)), n = numel(s); end
        end
        if n > 0, f = [L ':\' f(n+1:end)]; end
        out = f;
    otherwise
        error('nas_drive:action', 'unknown action %s', char(action))
end
end


function n = prefix_len(f, L)
% length of a \\sosiknas<n>\Lab_data\ prefix (or <L>:\ when L is given); 0 if none
n = 0;
m = regexp(f, '^\\\\sosiknas\d*\\lab_data\\', 'match', 'once', 'ignorecase');
if ~isempty(m), n = numel(m); return, end
if ~isempty(L) && numel(f) >= 3 && strcmpi(f(1:3), [L ':\']), n = 3; end
end
