function x_red = full_to_reduced(x_full)
    remove_idx = get_removed_idx();
    keep_idx = setdiff(1:42, remove_idx, 'stable');
    x_red = x_full(keep_idx);
end