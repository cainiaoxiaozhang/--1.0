function x_full = reduced_to_full(x_red)
    remove_idx = get_removed_idx();
    keep_idx = setdiff(1:42, remove_idx, 'stable');

    x_full = zeros(42,1);
    x_full(keep_idx) = x_red;
end