function [deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c] = unpack_theta_vector(theta_vec)
% theta_vec: 42x1
% 每条支链 14 个参数，共 3 条支链

    theta_vec = theta_vec(:);

    n_per_leg = 14;
    n_legs = 3;

    if length(theta_vec) ~= n_per_leg * n_legs
        error('theta_vec length must be %d, but got %d.', n_per_leg * n_legs, length(theta_vec));
    end

    deta_q       = zeros(3,1);
    deta_l       = zeros(3,1);
    deta_a       = zeros(3,3);
    deta_b       = zeros(3,3);
    deta_theta_b = zeros(3,3);
    deta_theta_c = zeros(3,3);

    for leg = 1:n_legs
        idx0 = (leg-1)*n_per_leg;

        block = theta_vec(idx0+1 : idx0+n_per_leg);

        deta_q(leg)         = block(1);
        deta_l(leg)         = block(2);
        deta_a(:,leg)       = block(3:5);
        deta_b(:,leg)       = block(6:8);
        deta_theta_b(:,leg) = block(9:11);
        deta_theta_c(:,leg) = block(12:14);
    end
end