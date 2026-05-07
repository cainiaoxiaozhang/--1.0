clc; clear; close all;

%% 机构参数
R = 0.330;
r = 0.250;
l = 0.600;
TL = 0;

%% 真实参数（仿真）
deta_q_true = zeros(3,1);
deta_l_true = zeros(3,1);

deta_a_true = zeros(3,3);
deta_b_true = zeros(3,3);
deta_theta_b_true = zeros(3,3);
deta_theta_c_true = zeros(3,3);

% 示例误差
deta_l_true       = -1e-1*[0.001; 0.001; 0.001];
deta_a_true       = -1e-1*[0.001; 0.001; 0.001] * [1 1 1];
deta_b_true       = 1e-1*[0.001; 0.001; 0.001] * [1 1 1];
deta_theta_b_true = -5e-1*ones(3,3) * 0.001;
deta_theta_c_true = -5e-1*ones(3,3) * 0.001;

%% 采样范围：先做角度校正
z_range = linspace(-0.600, -0.590, 4);
theta_x_range = deg2rad(linspace(-25, 25, 9));
theta_y_range = deg2rad(linspace(-25, 25, 9));

%% 参考零位
z_ref = -0.600;
tx_ref = 0;
ty_ref = 0;

[~, J_ang0, ~, ~] = err_mapping(z_ref, tx_ref, ty_ref, R, r, l, TL);
J_ang0_red = reduce_identification_matrix(J_ang0);

[~, ang0, ~] = inverse_kinematics_with_error(z_ref, tx_ref, ty_ref, ...
    R, r, l, deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
    deta_theta_b_true, deta_theta_c_true);

%% 堆叠角度辨识方程
J_all = [];
Y_all = [];

for z = z_range
    for theta_x = theta_x_range
        for theta_y = theta_y_range

            [~, J_ang, ~, ~] = err_mapping(z, theta_x, theta_y, R, r, l, ...
                 TL);

            J_ang_red = reduce_identification_matrix(J_ang);
            J_eff = J_ang_red;

            [~, ang_err, ~] = inverse_kinematics_with_error(z, theta_x, theta_y, ...
                R, r, l, deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
                deta_theta_b_true, deta_theta_c_true);

            y = ang_err;

            J_all = [J_all; J_eff];
            Y_all = [Y_all; y];
        end
    end
end

%% 可观测性
fprintf('Angle identification matrix size: %d x %d\n', size(J_all,1), size(J_all,2));
fprintf('rank(J_all) = %d\n', rank(J_all));

%% 最小二乘
x_red_hat = pinv(J_all) * Y_all;
x_full_hat = reduced_to_full(x_red_hat);

[deta_q_hat, deta_l_hat, deta_a_hat, deta_b_hat, deta_theta_b_hat, deta_theta_c_hat] ...
    = unpack_params_full(x_full_hat);

disp('角度校正辨识完成');

%% 角度补偿效果验证
err_before = [];
err_after  = [];

for z = z_range
    for theta_x = theta_x_range
        for theta_y = theta_y_range

            % 补偿前
            [~, ang_before, ~] = inverse_kinematics_with_error(z, theta_x, theta_y, ...
                R, r, l, deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
                deta_theta_b_true, deta_theta_c_true);

            % 用辨识参数预测角误差
            [~, J_ang, ~, ~] = err_mapping(z, theta_x, theta_y, R, r, l, ...
                TL);

            J_ang_red = reduce_identification_matrix(J_ang);
            ang_hat = J_ang_red * x_red_hat;

            % 简单前馈角补偿
            tx_cmd2 = theta_x ;
            ty_cmd2 = theta_y ;

            [~, ang_after, ~] = inverse_kinematics_with_error(z, tx_cmd2, ty_cmd2, ...
                R, r, l, deta_q_hat, deta_l_hat, deta_a_hat, deta_b_hat, deta_theta_b_hat, deta_theta_c_hat);

            err_before = [err_before; ang_before(:)'];
            err_after  = [err_after;  ang_after(:)'];
        end
    end
end

fprintf('Before compensation RMS theta_x = %.3f arcsec\n', rms(err_before(:,1))*206265);
fprintf('Before compensation RMS theta_y = %.3f arcsec\n', rms(err_before(:,2))*206265);
fprintf('After  compensation RMS theta_x = %.3f arcsec\n', rms(err_after(:,1))*206265);
fprintf('After  compensation RMS theta_y = %.3f arcsec\n', rms(err_after(:,2))*206265);