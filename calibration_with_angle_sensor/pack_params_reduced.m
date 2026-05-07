function x_red = pack_params_reduced(deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)

    x_full = pack_params_full(deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c);
    x_red = full_to_reduced(x_full);
end