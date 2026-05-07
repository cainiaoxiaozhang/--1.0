function [deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c] = unpack_params_reduced(x_red)

    x_full = reduced_to_full(x_red);
    [deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c] = unpack_params_full(x_full);
end