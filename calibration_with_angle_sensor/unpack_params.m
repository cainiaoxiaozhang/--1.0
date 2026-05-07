function [deta_q, deta_l, deta_a, deta_b, deta_theta_b, deta_theta_c] = unpack_params(x)

    % 每条支链14个参数
    deta_r1 = x(1:14);
    deta_r2 = x(15:28);
    deta_r3 = x(29:42);

    % 初始化
    deta_q = zeros(3,1);
    deta_l = zeros(3,1);
    deta_a = zeros(3,3);
    deta_b = zeros(3,3);
    deta_theta_b = zeros(3,3);
    deta_theta_c = zeros(3,3);

    % 第1条支链
    deta_q(1) = deta_r1(1);
    deta_l(1) = deta_r1(2);
    deta_a(:,1) = deta_r1(3:5);
    deta_b(:,1) = deta_r1(6:8);
    deta_theta_b(:,1) = deta_r1(9:11);
    deta_theta_c(:,1) = deta_r1(12:14);

    % 第2条支链
    deta_q(2) = deta_r2(1);
    deta_l(2) = deta_r2(2);
    deta_a(:,2) = deta_r2(3:5);
    deta_b(:,2) = deta_r2(6:8);
    deta_theta_b(:,2) = deta_r2(9:11);
    deta_theta_c(:,2) = deta_r2(12:14);

    % 第3条支链
    deta_q(3) = deta_r3(1);
    deta_l(3) = deta_r3(2);
    deta_a(:,3) = deta_r3(3:5);
    deta_b(:,3) = deta_r3(6:8);
    deta_theta_b(:,3) = deta_r3(9:11);
    deta_theta_c(:,3) = deta_r3(12:14);
end