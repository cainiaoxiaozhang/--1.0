clc;
clear;
close all;

%% =========================================================
%  0. 数据准备
%  你可以把这一段替换成你自己的数据
%  需要最终提供以下变量：
%    S_true         : Ns x 3
%    P_theory       : Np x 3
%    P_actual_true  : Np x 3
%    l_meas         : Ns x Np
%    S_init         : Ns x 3
%    P_init         : Np x 3
%% =========================================================

%% =========================
% 1. 姿态轨迹（你原来的测量点）
% ==========================
theta_x_range = linspace(deg2rad(-40), deg2rad(40), 9);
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
deta_theta_b_true = 1e0*ones(3,3) * 0.001;
deta_theta_c_true = 1e0*ones(3,3) * 0.001;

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
Ns = 5;

S_nominal = [...
    -1.30, 1.20,  -1.30;
     1.30, 1.20,  -1.30;
    -1.30, 1.20,  -3.30;
     1.30, 1.20,  -3.30
     1.30, 2.20,  -3.30];

base_install_error_level = 0.005; % 5 mm -> 这里单位按你的系统自己统一，若是m则是50um
S_true = S_nominal + base_install_error_level * randn(size(S_nominal));

L_true = [0.0; 0.0; 0.0; 0.0;0];   % 死程
noise_sigma = 1e-7;                  % 测量噪声

%% =========================
% 6. 生成激光长度测量
% ==========================
l_meas = simulate_laserbar_measurement(S_true, L_true, P_actual_true, noise_sigma);

Ns = size(S_true,1);
Np = size(P_actual_true,1);
fprintf('数据准备完成。\n');
fprintf('Ns = %d, Np = %d\n', Ns, Np);

%% =========================================================
%  1. 联合优化
%% =========================================================

[S_est, P_actual_est, resnorm, residual] = integrated_calibration_joint_singlefile( ...
    P_theory, l_meas, S_nominal, P_theory);

%% =========================================================
%  2. 直接误差统计
%% =========================================================
evaluate_calibration_result_singlefile(S_est, P_actual_est, S_true, P_actual_true, P_theory);

%% =========================================================
%  3. 刚体对齐后误差统计（用于诊断）
%% =========================================================

X_est  = [S_est; P_actual_est];
X_true = [S_true; P_actual_true];

[X_aligned, R_align, t_align] = rigid_align_3d_singlefile(X_est, X_true);

S_est_aligned = X_aligned(1:Ns, :);
P_est_aligned = X_aligned(Ns+1:end, :);

errS_align = vecnorm(S_est_aligned - S_true, 2, 2);
errP_align = vecnorm(P_est_aligned - P_actual_true, 2, 2);

fprintf('\n===== 刚体对齐后误差统计 =====\n');
fprintf('Base  RMS error = %.6e\n', sqrt(mean(errS_align.^2)));
fprintf('Point RMS error = %.6e\n', sqrt(mean(errP_align.^2)));
fprintf('Base  MAX error = %.6e\n', max(errS_align));
fprintf('Point MAX error = %.6e\n', max(errP_align));

%% =========================================================
%  4. 内部几何误差检查
%% =========================================================
evaluate_internal_geometry_singlefile(S_est, P_actual_est, S_true, P_actual_true);

%% =========================================================
%  5. 可视化（可选）
%% =========================================================
figure('Color','w');
subplot(1,2,1);
plot3(S_true(:,1), S_true(:,2), S_true(:,3), 'ro', 'MarkerSize',8, 'LineWidth',2); hold on;
plot3(S_est(:,1), S_est(:,2), S_est(:,3), 'bx', 'MarkerSize',8, 'LineWidth',2);
plot3(P_actual_true(:,1), P_actual_true(:,2), P_actual_true(:,3), 'g.');
plot3(P_actual_est(:,1), P_actual_est(:,2), P_actual_est(:,3), 'k.');
grid on; axis equal;
legend('S true','S est','P true','P est');
title('直接坐标比较');

subplot(1,2,2);
plot3(S_true(:,1), S_true(:,2), S_true(:,3), 'ro', 'MarkerSize',8, 'LineWidth',2); hold on;
plot3(S_est_aligned(:,1), S_est_aligned(:,2), S_est_aligned(:,3), 'bx', 'MarkerSize',8, 'LineWidth',2);
plot3(P_actual_true(:,1), P_actual_true(:,2), P_actual_true(:,3), 'g.');
plot3(P_est_aligned(:,1), P_est_aligned(:,2), P_est_aligned(:,3), 'k.');
grid on; axis equal;
legend('S true','S est aligned','P true','P est aligned');
title('刚体对齐后比较');

fprintf('\n脚本执行完毕。\n');

%% =========================================================
%  本地函数区
%% =========================================================

function [S_est, P_actual_est, resnorm, residual] = integrated_calibration_joint_singlefile( ...
    P_theory, l_meas, S_init, P_init)

    %#ok<INUSD> % P_theory 当前版本中不直接参与优化，仅保留接口一致性

    Ns = size(S_init,1);
    Np = size(P_init,1);

    if Ns < 3
        error('至少需要 3 个基站才能固定三维参考系。');
    end

    % -------------------------------------------------
    % 参考系约束
    % 固定 6 个自由度：
    % S1: x,y,z 固定
    % S2: y,z 固定，仅 x 可变
    % S3: z 固定，仅 x,y 可变
    % -------------------------------------------------
    x0 = pack_variables_with_constraints_singlefile(S_init, P_init);

    opts = optimoptions('lsqnonlin', ...
        'Display', 'iter', ...
        'Algorithm', 'levenberg-marquardt', ...
        'MaxIterations', 500, ...
        'MaxFunctionEvaluations', 2e5, ...
        'FunctionTolerance', 1e-14, ...
        'StepTolerance', 1e-14);

    fun = @(x) joint_residuals_with_constraints_singlefile(x, l_meas, S_init, Ns, Np);

    [x_opt, resnorm, residual] = lsqnonlin(fun, x0, [], [], opts);

    [S_est, P_actual_est] = unpack_variables_with_constraints_singlefile(x_opt, S_init, Ns, Np);

    final_rms = sqrt(mean(residual.^2));
    final_max = max(abs(residual));

    fprintf('\n===== 联合优化结束 =====\n');
    fprintf('Final residual RMS = %.6e\n', final_rms);
    fprintf('Final residual MAX = %.6e\n', final_max);
end

function r = joint_residuals_with_constraints_singlefile(x, l_meas, S_ref, Ns, Np)

    [S, P] = unpack_variables_with_constraints_singlefile(x, S_ref, Ns, Np);

    r = zeros(Ns * Np, 1);
    idx = 1;

    for j = 1:Ns
        Sj = S(j,:);
        for i = 1:Np
            Pi = P(i,:);
            r(idx) = norm(Pi - Sj) - l_meas(j,i);
            idx = idx + 1;
        end
    end
end

function x = pack_variables_with_constraints_singlefile(S, P)
% 约束规则：
% S1: x,y,z 固定
% S2: y,z 固定，仅 x2 为未知
% S3: z 固定，仅 x3,y3 为未知
% S4...Ns: 全部未知
% P1...Np: 全部未知

    Ns = size(S,1);

    if Ns < 3
        error('至少需要 3 个基站。');
    end

    s_free = [];

    % S2: x2
    s_free = [s_free; S(2,1)];

    % S3: x3, y3
    s_free = [s_free; S(3,1); S(3,2)];

    % S4...Ns: 全部三维
    for j = 4:Ns
        s_free = [s_free; S(j,1); S(j,2); S(j,3)];
    end

    % 所有点坐标全部未知
    p_vec = reshape(P.', [], 1);

    x = [s_free; p_vec];
end

function [S, P] = unpack_variables_with_constraints_singlefile(x, S_ref, Ns, Np)
% 根据约束规则，从自由变量向量恢复完整 S, P
%
% S1: 固定为 S_ref(1,:)
% S2: 仅 x 分量可变；y,z 固定
% S3: 仅 x,y 可变；z 固定
% S4...Ns: 全部可变

    S = zeros(Ns,3);

    % 固定参考值
    S(1,:) = S_ref(1,:);
    S(2,:) = S_ref(2,:);
    S(3,:) = S_ref(3,:);

    idx = 1;

    % S2: x2
    S(2,1) = x(idx); idx = idx + 1;

    % S3: x3, y3
    S(3,1) = x(idx); idx = idx + 1;
    S(3,2) = x(idx); idx = idx + 1;

    % S4...Ns
    for j = 4:Ns
        S(j,1) = x(idx); idx = idx + 1;
        S(j,2) = x(idx); idx = idx + 1;
        S(j,3) = x(idx); idx = idx + 1;
    end

    % 剩余部分是 P
    p_vec = x(idx:end);

    if length(p_vec) ~= 3*Np
        error('变量长度与点数不一致。');
    end

    P = reshape(p_vec, 3, Np).';
end

function [X_aligned, R, t] = rigid_align_3d_singlefile(X_est, X_true)
% X_est, X_true: N x 3

    cent_est  = mean(X_est, 1);
    cent_true = mean(X_true, 1);

    A = X_est  - cent_est;
    B = X_true - cent_true;

    H = A' * B;
    [U,~,V] = svd(H);

    R = V * U';

    if det(R) < 0
        V(:,3) = -V(:,3);
        R = V * U';
    end

    t = cent_true' - R * cent_est';
    X_aligned = (R * X_est')' + t';
end

function evaluate_calibration_result_singlefile(S_est, P_est, S_true, P_true, P_theory)

    base_err = vecnorm(S_est - S_true, 2, 2);
    point_err = vecnorm(P_est - P_true, 2, 2);

    volumetric_err_true = P_true - P_theory;
    volumetric_err_est  = P_est  - P_theory;
    volumetric_diff = vecnorm(volumetric_err_est - volumetric_err_true, 2, 2);

    fprintf('\n===== 基站标定误差统计 =====\n');
    fprintf('max abs base error = %.6e\n', max(base_err));
    fprintf('rms base error     = %.6e\n', sqrt(mean(base_err.^2)));

    fprintf('\n===== 实际点标定误差统计 =====\n');
    fprintf('max abs point error = %.6e\n', max(point_err));
    fprintf('rms point error     = %.6e\n', sqrt(mean(point_err.^2)));

    fprintf('\n===== 误差恢复误差统计 =====\n');
    fprintf('max abs volumetric error diff = %.6e\n', max(volumetric_diff));
    fprintf('rms volumetric error diff     = %.6e\n', sqrt(mean(volumetric_diff.^2)));
end

function evaluate_internal_geometry_singlefile(S_est, P_est, S_true, P_true)

    % 点-点距离误差
    Np = size(P_est,1);
    PP_err = [];

    for i = 1:Np
        for k = i+1:Np
            d_est  = norm(P_est(i,:) - P_est(k,:));
            d_true = norm(P_true(i,:) - P_true(k,:));
            PP_err(end+1,1) = d_est - d_true; %#ok<AGROW>
        end
    end

    fprintf('\n===== 点-点距离误差统计 =====\n');
    fprintf('PP RMS = %.6e\n', sqrt(mean(PP_err.^2)));
    fprintf('PP MAX = %.6e\n', max(abs(PP_err)));

    % 基站-基站距离误差
    Ns = size(S_est,1);
    SS_err = [];

    for j = 1:Ns
        for k = j+1:Ns
            d_est  = norm(S_est(j,:) - S_est(k,:));
            d_true = norm(S_true(j,:) - S_true(k,:));
            SS_err(end+1,1) = d_est - d_true; %#ok<AGROW>
        end
    end

    fprintf('\n===== 基站-基站距离误差统计 =====\n');
    fprintf('SS RMS = %.6e\n', sqrt(mean(SS_err.^2)));
    fprintf('SS MAX = %.6e\n', max(abs(SS_err)));
end