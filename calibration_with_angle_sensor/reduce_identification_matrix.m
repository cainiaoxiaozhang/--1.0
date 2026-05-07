function J_red = reduce_identification_matrix(J_full)
    remove_idx = get_removed_idx();
    keep_idx = setdiff(1:42, remove_idx, 'stable');
    J_red = J_full(:, keep_idx);
end