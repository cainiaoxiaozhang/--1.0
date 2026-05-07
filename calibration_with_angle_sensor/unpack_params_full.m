function [deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c] = unpack_params_full(x_full)

    deta_q = zeros(3,1);
    deta_l = zeros(3,1);
    deta_a = zeros(3,3);
    deta_b = zeros(3,3);
    deta_theta_b = zeros(3,3);
    deta_theta_c = zeros(3,3);

    for i = 1:3
        idx1 = (i-1)*14 + 1;
        idx2 = i*14;
        deta_ri = x_full(idx1:idx2);

        deta_q(i) = deta_ri(1);
        deta_l(i) = deta_ri(2);
        deta_a(:,i) = deta_ri(3:5);
        deta_b(:,i) = deta_ri(6:8);
        deta_theta_b(:,i) = deta_ri(9:11);
        deta_theta_c(:,i) = deta_ri(12:14);
    end
end