function x_full = pack_params_full(deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c)

    deta_r1 = [deta_q(1), deta_l(1), deta_a(:,1)', deta_b(:,1)', ...
               deta_theta_b(:,1)', deta_theta_c(:,1)'];

    deta_r2 = [deta_q(2), deta_l(2), deta_a(:,2)', deta_b(:,2)', ...
               deta_theta_b(:,2)', deta_theta_c(:,2)'];

    deta_r3 = [deta_q(3), deta_l(3), deta_a(:,3)', deta_b(:,3)', ...
               deta_theta_b(:,3)', deta_theta_c(:,3)'];

    x_full = [deta_r1, deta_r2, deta_r3]';
end