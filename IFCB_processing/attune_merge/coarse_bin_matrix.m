function G = coarse_bin_matrix(fine_edges, coarse_edges)
% function G = coarse_bin_matrix(fine_edges, coarse_edges)
% Sparse [fine bins x coarse bins] 0/1 matrix: X_fine * G sums fine-bin
% values into coarse bins. Every coarse edge must be a fine edge, so the sums
% are exact (no splitting of fine bins).

[tf, loc] = ismember(coarse_edges, fine_edges);
if ~all(tf)
    error('coarse_bin_matrix: coarse edges not in the fine edges: %s', mat2str(coarse_edges(~tf)));
end
nf = numel(fine_edges) - 1; nc = numel(coarse_edges) - 1;
G = sparse(nf, nc);
for c = 1:nc
    G(loc(c):loc(c+1)-1, c) = 1; %#ok<SPRIX>
end
end
