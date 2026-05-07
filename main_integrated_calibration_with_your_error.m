clc; clear; close all;

%% =========================
% 1. 姿态轨迹（你原来的测量点）
% ==========================
theta_x_range = linspace(deg2rad(-40), deg2rad(40), 8);
theta_y_range = linspace(deg2rad(-40), deg2rad(40), 9);
TL_range      = linspace(0.435, 0.65, 2);
z_range       = [-1];   % 你原代码里 z_i = 1

[TL_vals, theta_x_vals, theta_y_vals, z_vals] = ndgrid(TL_range, theta_x_range, theta_y_range, z_range);
num_poses = numel(theta_x_vals);

pose_data = struct('z', {}, 'theta_x', {}, 'theta_y', {}, 'TL', {});
for i = 1:num_poses
    pose_data(i).z = z_vals(i);
    pose_data(i).theta_x = theta_x_vals(i);
    pose_data(i).theta_y = theta_y_vals(i);
    pose_data(i).TL = TL_vals(i);
end

%% =========================
% 2. 名义机构参数
% ==========================
R = 0.330;
r = 0.250;
l = 0.600;

%% =========================
% 3. 真实误差参数（直接用你给的）
% ==========================
deta_q_true = 1e-1*[0.001; 0.001; 0.001];
deta_l_true = 1e-1*[0.001; 0.001; 0.001];
deta_a_true = 1e-1*[0.001; 0.001; 0.001] * [1 1 1];
deta_b_true = 1e-1*[0.001; 0.001; 0.001] * [1 1 1];
deta_theta_b_true = 1e-0*ones(3,3) * 0.001;
deta_theta_c_true = 1e-0*ones(3,3) * 0.001;

%% =========================
% 4. 把姿态点映射为“机床坐标系理论点”
%    这里只是接口层，你后面可替换为更准确的名义刀尖点表达
% ==========================
P_theory = zeros(num_poses, 3);
E_true = zeros(num_poses, 3);
P_actual_true = zeros(num_poses, 3);

for i = 1:num_poses
    z_i       = pose_data(i).z;
    theta_x_i = pose_data(i).theta_x;
    theta_y_i = pose_data(i).theta_y;
    TL_i      = pose_data(i).TL;

    % 理论点：这里给一个机床坐标系下的名义映射
    P_theory(i,:) = nominal_machine_point_from_pose(R,r,l,z_i, theta_x_i, theta_y_i, TL_i);

    % 用你的代码生成该姿态下的3维误差
    E_true(i,:) = inverse_kinematics_with_error( ...
        z_i, theta_x_i, theta_y_i, R, r, l, ...
        deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
        deta_theta_b_true, deta_theta_c_true, TL_i ).';

    % 实际点 = 理论点 + 误差
    P_actual_true(i,:) = P_theory(i,:) + E_true(i,:);
end

%% =========================
% 5. 设置基站（机床坐标系）
% ==========================
Ns = 4;

S_nominal = [...
    -1.30, 1.20,  -1.30;
     1.30, 2.20,  -1.30;
    -1.30, 1.20,  -3.30;
     1.30, 1.20,  -3.30;
     ];

base_install_error_level = 0.005; % 0.05 mm -> 这里单位按你的系统自己统一，若是m则是50um
S_true = S_nominal + base_install_error_level * randn(size(S_nominal));

L_true = [0.0; 0.0; 0.0; 0.0;0;0];   % 死程
noise_sigma = 1e-7;                  % 测量噪声

%% =========================
% 6. 生成激光长度测量
% ==========================
l_meas = simulate_laserbar_measurement(S_true, L_true, P_actual_true, noise_sigma);

%% =========================
% 7. 综合标定
% ==========================
eps_base = 1e-10;
max_iter = 400;

[S_est,  P_actual_est] = integrated_calibration(P_theory, l_meas, S_nominal, eps_base, max_iter);

%% =========================
% 8. 恢复误差
% ==========================
E_est = P_actual_est - P_theory;

%% =========================
% 9. 结果评估
% ==========================
base_err = S_est - S_true;
point_err = P_actual_est - P_actual_true;
vol_err_diff = E_est - E_true;
Ns = size(S_est,1);
Np = size(P_actual_est,1);

R = zeros(Ns, Np);
for j = 1:Ns
    for i = 1:Np
        R(j,i) = norm(P_actual_est(i,:) - S_est(j,:)) - l_meas(j,i);
    end
end

fprintf('Final residual RMS = %.6e\n', sqrt(mean(R(:).^2)));
fprintf('Final residual MAX = %.6e\n', max(abs(R(:))));
fprintf('\n===== 基站标定误差统计 =====\n');
fprintf('max abs base error = %.6e\n', max(abs(base_err(:))));
fprintf('rms base error     = %.6e\n', sqrt(mean(base_err(:).^2)));

fprintf('\n===== 实际点标定误差统计 =====\n');
fprintf('max abs point error = %.6e\n', max(abs(point_err(:))));
fprintf('rms point error     = %.6e\n', sqrt(mean(point_err(:).^2)));

fprintf('\n===== 误差恢复误差统计 =====\n');
fprintf('max abs volumetric error diff = %.6e\n', max(abs(vol_err_diff(:))));
fprintf('rms volumetric error diff     = %.6e\n', sqrt(mean(vol_err_diff(:).^2)));
X_est  = [S_est; P_actual_est];
X_true = [S_true; P_actual_true];

[X_aligned, R_align, t_align] = rigid_align_3d(X_est, X_true);

Ns = size(S_true,1);

S_est_aligned = X_aligned(1:Ns, :);
P_est_aligned = X_aligned(Ns+1:end, :);

errS_align = vecnorm(S_est_aligned - S_true, 2, 2);
errP_align = vecnorm(P_est_aligned - P_actual_true, 2, 2);

fprintf('After rigid alignment:\n');
fprintf('Base  RMS error = %.6e\n', sqrt(mean(errS_align.^2)));
fprintf('Point RMS error = %.6e\n', sqrt(mean(errP_align.^2)));
fprintf('Base  MAX error = %.6e\n', max(errS_align));
fprintf('Point MAX error = %.6e\n', max(errP_align));

Np = size(P_actual_est,1);
PP_err = [];

for i = 1:Np
    for k = i+1:Np
        d_est  = norm(P_actual_est(i,:) - P_actual_est(k,:));
        d_true = norm(P_actual_true(i,:) - P_actual_true(k,:));
        PP_err(end+1,1) = d_est - d_true;
    end
end


fprintf('\n===== 点-点距离误差统计 =====\n');
fprintf('PP RMS = %.6e\n', sqrt(mean(PP_err.^2)));
fprintf('PP MAX = %.6e\n', max(abs(PP_err)));

Ns = size(S_est,1);
SS_err = [];

for j = 1:Ns
    for k = j+1:Ns
        d_est  = norm(S_est(j,:) - S_est(k,:));
        d_true = norm(S_true(j,:) - S_true(k,:));
        SS_err(end+1,1) = d_est - d_true;
    end
end

fprintf('\n===== 基站-基站距离误差统计 =====\n');
fprintf('SS RMS = %.6e\n', sqrt(mean(SS_err.^2)));
fprintf('SS MAX = %.6e\n', max(abs(SS_err)));
%% =========================
% 10. 可视化
% ==========================
figure;
% plot3(P_theory(:,1), P_theory(:,2), P_theory(:,3), 'bo', 'DisplayName', '理论点'); hold on;
plot3(P_actual_true(:,1), P_actual_true(:,2), P_actual_true(:,3), 'r.', 'DisplayName', '实际点(真实)');hold on;
plot3(P_actual_est(:,1), P_actual_est(:,2), P_actual_est(:,3), 'gx', 'DisplayName', '实际点(标定)');
% plot3(S_true(:,1), S_true(:,2), S_true(:,3), 'ks', 'LineWidth', 2, 'DisplayName', '基站(真实)');
% plot3(S_est(:,1), S_est(:,2), S_est(:,3), 'md', 'LineWidth', 2, 'DisplayName', '基站(标定)');
grid on; axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
legend;
title('结合你的误差模型的多边测量综合标定');

figure;
subplot(3,1,1);
plot(E_true(:,1), 'b-o'); hold on; plot(E_est(:,1), 'r--x');
ylabel('\DeltaX'); legend('真实','恢复'); grid on;

subplot(3,1,2);
plot(E_true(:,2), 'b-o'); hold on; plot(E_est(:,2), 'r--x');
ylabel('\DeltaY'); grid on;

subplot(3,1,3);
plot(E_true(:,3), 'b-o'); hold on; plot(E_est(:,3), 'r--x');
ylabel('\DeltaZ'); xlabel('点序号'); grid on;
sgtitle('由综合标定恢复的空间误差');