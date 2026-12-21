function n = nas_group_write(root, sid)
% function n = nas_group_write(root, sid)
% Give the lab's groups write access to a NAS output folder and every folder
% under it, so other people's review pages can save there (bead_review_decisions.csv,
% review_decisions.csv in bead_calibrated\). Folders made from Windows (MATLAB mkdir)
% come out without the groups' write.
% SIDs are looked up on the NAS (LookupAccountSid with system sosiknas2): this
% computer is not on the domain.
%
%   root  folder, e.g. <cruise>\bead_calibrated\ (only \\sosiknas... paths; others
%         are left alone)
%   sid   group SID(s), char or cellstr. Default: the Unix group on cruise_data
%         (S-1-22-2-60671) and the lab AD group ADMIN\SG-Sosiklab
%         (S-1-5-21-1864279691-17913161-219401328-48457; domain members such as
%         ADMIN\epeacock write through it)
%   n     number of folders changed
%
% Adds (OI)(CI)(RX,W,DC) for each group where it is missing, through .NET's access-only
% ACL calls: icacls and Set-Acl can't set these Unix SIDs ("No mapping between account
% names and security IDs"). A failure is a warning, never an error.
%
% Dec 2026

if nargin < 2 || isempty(sid)
    sid = {'S-1-22-2-60671' 'S-1-5-21-1864279691-17913161-219401328-48457'};
end
sid = cellstr(sid);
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
    sub = System.IO.Directory.GetDirectories(root, '*', System.IO.SearchOption.AllDirectories);
    dirs = [{root}; cell(sub.Length, 1)];
    for k = 1:sub.Length, dirs{k + 1} = char(sub(k)); end
    for k = 1:numel(dirs)
        di = System.IO.DirectoryInfo(dirs{k});
        acl = di.GetAccessControl(A);
        sddl = char(acl.GetSecurityDescriptorSddlForm(A));
        add = sid(~cellfun(@(g) has_write(sddl, g), sid));
        if isempty(add), continue, end
        for g = 1:numel(add)
            acl.AddAccessRule(System.Security.AccessControl.FileSystemAccessRule( ...
                System.Security.Principal.SecurityIdentifier(add{g}), rights, inh, ...
                System.Security.AccessControl.PropagationFlags.None, ...
                System.Security.AccessControl.AccessControlType.Allow));
        end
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
