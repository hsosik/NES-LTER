function n = nas_group_write(root, sid)
% function n = nas_group_write(root, sid)
% Give the lab's Unix group write access to a NAS output folder and every folder
% under it, so other people's review pages can save there (bead_review_decisions.csv,
% review_decisions.csv in bead_calibrated\). Folders made from Windows (MATLAB mkdir)
% come out without the group's write.
%
%   root  folder, e.g. <cruise>\bead_calibrated\ (only \\sosiknas... paths; others
%         are left alone)
%   sid   group SID (default S-1-22-2-60671, the group on cruise_data)
%   n     number of folders changed
%
% Adds (OI)(CI)(RX,W,DC) for the group where it is missing, through .NET's access-only
% ACL calls: icacls and Set-Acl can't set these Unix SIDs ("No mapping between account
% names and security IDs"). A failure is a warning, never an error.
%
% Dec 2026

if nargin < 2 || isempty(sid), sid = 'S-1-22-2-60671'; end
n = 0;
root = regexprep(char(root), '[\\/]+$', '');
if ~ispc || ~startsWith(lower(root), '\\sosiknas') || ~isfolder(root), return, end
try
    A = System.Security.AccessControl.AccessControlSections.Access;
    rights = bitor(bitor(System.Security.AccessControl.FileSystemRights.ReadAndExecute, ...
        System.Security.AccessControl.FileSystemRights.Write), ...
        System.Security.AccessControl.FileSystemRights.DeleteSubdirectoriesAndFiles);
    inh = bitor(System.Security.AccessControl.InheritanceFlags.ContainerInherit, ...
        System.Security.AccessControl.InheritanceFlags.ObjectInherit);
    rule = System.Security.AccessControl.FileSystemAccessRule( ...
        System.Security.Principal.SecurityIdentifier(sid), rights, inh, ...
        System.Security.AccessControl.PropagationFlags.None, ...
        System.Security.AccessControl.AccessControlType.Allow);
    sub = System.IO.Directory.GetDirectories(root, '*', System.IO.SearchOption.AllDirectories);
    dirs = [{root}; cell(sub.Length, 1)];
    for k = 1:sub.Length, dirs{k + 1} = char(sub(k)); end
    for k = 1:numel(dirs)
        di = System.IO.DirectoryInfo(dirs{k});
        acl = di.GetAccessControl(A);
        if has_write(char(acl.GetSecurityDescriptorSddlForm(A)), sid), continue, end
        acl.AddAccessRule(rule);
        di.SetAccessControl(acl);
        n = n + 1;
    end
catch e
    warning('nas_group_write:failed', 'Group write not set under %s: %s', root, e.message)
end
end

function tf = has_write(sddl, sid)
% an allow ACE for sid with write-data rights
t = regexp(sddl, ['\(A;[^;]*;([^;]*);[^;]*;[^;]*;' sid '\)'], 'tokens');
tf = false;
for k = 1:numel(t)
    r = t{k}{1};
    if startsWith(r, '0x'), tf = tf || bitand(hex2dec(r(3:end)), 2) > 0;
    else, tf = tf || any(contains(r, {'FA' 'FW' 'GA' 'GW'}));
    end
end
end
