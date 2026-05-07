clc; clear; close all;

%% =========================
% 1. 姿态轨迹（你原来的测量点）
% ==========================
theta_x_range = linspace(deg2rad(-40), deg2rad(40), 9);
theta_y_range = linspace(deg2rad(-40), deg2rad(40), 9);
TL_range      = linspace(0.435, 0.65, 2);
z_range       = linspace(-1, -1.5, 1);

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
% 3. 真实误差参数
% ==========================
deta_q_true       = 0e-1*[0.001; 0.001; 0.001];
deta_l_true       = 1e-1*[0.001; 0.001; 0.001];
deta_a_true       = 1e-1*[0.001; 0.001; 0.001] * [1 1 1];
deta_b_true       = 1e-1*[0.001; 0.001; 0.001] * [1 1 1];
deta_theta_b_true = 1e-1*ones(3,3) * 0.001;
deta_theta_c_true = 1e-1*ones(3,3) * 0.001;
% 
% [~,temp]= inverse_kinematics_with_error( ...
%         -1, 0, 0, R, r, l, ...
%         deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
%         deta_theta_b_true, deta_theta_c_true, 0 );
% deta_q_true=temp(1,1:3);
deta_r1_true = [ ...
    deta_q_true(1), ...
    deta_l_true(1), ...
    deta_a_true(:,1).', ...
    deta_b_true(:,1).', ...
    deta_theta_b_true(:,1).', ...
    deta_theta_c_true(:,1).' ...
];

deta_r2_true = [ ...
    deta_q_true(2), ...
    deta_l_true(2), ...
    deta_a_true(:,2).', ...
    deta_b_true(:,2).', ...
    deta_theta_b_true(:,2).', ...
    deta_theta_c_true(:,2).' ...
];

deta_r3_true = [ ...
    deta_q_true(3), ...
    deta_l_true(3), ...
    deta_a_true(:,3).', ...
    deta_b_true(:,3).', ...
    deta_theta_b_true(:,3).', ...
    deta_theta_c_true(:,3).' ...
];

theta_true = [deta_r1_true, deta_r2_true, deta_r3_true].';
m = length(theta_true);

%% =========================
% 4. 生成理论点 / 真实点 / 误差映射
% ==========================
P_theory = zeros(num_poses, 3);
E_true = zeros(num_poses, 3);
P_actual_true = zeros(num_poses, 3);
J_cell = cell(num_poses, 1);

for i = 1:num_poses
    z_i       = pose_data(i).z;
    theta_x_i = pose_data(i).theta_x;
    theta_y_i = pose_data(i).theta_y;
    TL_i      = pose_data(i).TL;

    P_theory(i,:) = nominal_machine_point_from_pose(R, r, l, z_i, theta_x_i, theta_y_i, TL_i);

    J_i = err_mapping(z_i, theta_x_i, theta_y_i, R, r, l, TL_i);
    J_cell{i} = J_i;

    [temp,~] = inverse_kinematics_with_error( ...
        z_i, theta_x_i, theta_y_i, R, r, l, ...
        deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
        deta_theta_b_true, deta_theta_c_true, TL_i );
    % E_true(i,:)=temp;

    E_true(i,:)=J_i*theta_true;
    temp-E_true(i,:)'

    P_actual_true(i,:) = P_theory(i,:) + E_true(i,:);
end

%% =========================
% 5. 设置基站（机床坐标系）
% ==========================
Ns = 4;

S_nominal = [...
    -1.30, 1.20,  -1.30;
     1.30, 1.20,  -1.30;
    -1.30, 1.20,  -3.30;
     1.30, 2.20,  -3.30;
];

base_install_error_level = 0.005;
S_true = S_nominal + base_install_error_level * randn(size(S_nominal));

L_true = [0.0; 0.0; 0.0; 0.0; 0; 0];
noise_sigma = 1e-7;

%% =========================
% 6. 生成激光长度测量
% ==========================
l_meas = simulate_laserbar_measurement(S_true, L_true, P_actual_true, noise_sigma);

%% =========================
% 7. 划分训练集 / 测试集
% ==========================
rng(1);
idx_all = randperm(num_poses);

train_ratio = 1;
% num_train = round(train_ratio * num_poses);
num_train = num_poses;
idx_train = idx_all(1:num_train);
idx_test  = idx_all(1:num_train);

P_theory_train = P_theory(idx_train, :);
P_theory_test  = P_theory(idx_test, :);

P_actual_true_train = P_actual_true(idx_train, :);
P_actual_true_test  = P_actual_true(idx_test, :);

E_true_train = E_true(idx_train, :);
E_true_test  = E_true(idx_test, :);

J_cell_train = J_cell(idx_train);
J_cell_test  = J_cell(idx_test);

l_meas_train = l_meas(:, idx_train);
l_meas_test  = l_meas(:, idx_test);

pose_train = pose_data(idx_train);
pose_test  = pose_data(idx_test);

%% =========================
% 7.5 以参考零姿态点定义新的机床坐标系（最小改动）
% ==========================
tol_ang = 1e-12;

idx_zero_train = [];
for i = 1:numel(pose_train)
    if abs(pose_train(i).theta_x) < tol_ang && abs(pose_train(i).theta_y) < tol_ang
        idx_zero_train(end+1) = i; %#ok<AGROW>
    end
end

if isempty(idx_zero_train)
    error('训练集中没有 theta_x=0 且 theta_y=0 的样本，无法建立参考坐标系。');
end

ref_idx = idx_zero_train(1);

fprintf('\n================ 参考点坐标系定义 ================\n');
fprintf('ref_idx = %d\n', ref_idx);
fprintf('ref pose: theta_x = %.6e, theta_y = %.6e, z = %.6e, TL = %.6e\n', ...
    pose_train(ref_idx).theta_x, pose_train(ref_idx).theta_y, ...
    pose_train(ref_idx).z, pose_train(ref_idx).TL);

P_ref = P_theory_train(ref_idx, :);
P_ref_true = P_actual_true_train(ref_idx, :);

P_theory_train_rel = P_theory_train - P_ref;
P_theory_test_rel  = P_theory_test  - P_ref;

P_actual_true_train_rel = P_actual_true_train - P_ref_true;
P_actual_true_test_rel  = P_actual_true_test  - P_ref_true;

S_nominal_rel = S_nominal - P_ref;
S_true_rel    = S_true    - P_ref_true;

J_ref = J_cell_train{ref_idx};

J_cell_train_rel = cell(size(J_cell_train));
for i = 1:numel(J_cell_train)
    J_cell_train_rel{i} = J_cell_train{i} ;%- J_ref;
end

J_cell_test_rel = cell(size(J_cell_test));
for i = 1:numel(J_cell_test)
    J_cell_test_rel{i} = J_cell_test{i} ;%- J_ref;
end

fprintf('norm(J_ref_rel) = %.6e\n', norm(J_cell_train_rel{ref_idx}, 'fro'));

%% =========================
% 8. 联合标定：只用训练集辨识 S 和 theta（相对参考点坐标系）
% ==========================
theta_init = zeros(m,1);

lambda_s = 1e-6;
lambda_theta = 1e-8;

[S_est_rel, theta_est, P_actual_est_train_rel, resnorm, residual, exitflag, output] = ...
    integrated_calibration_theta( ...
        P_theory_train_rel, J_cell_train_rel, l_meas_train, S_nominal_rel, theta_init, lambda_s, lambda_theta);

% 恢复到原坐标系表达（如果后续还想继续用旧变量名）
S_est = S_est_rel + P_ref;
P_actual_est_train = P_actual_est_train_rel + P_ref;

%% =========================
% 9. 训练集恢复误差
% ==========================
E_est_train = P_actual_est_train_rel - P_theory_train_rel;

fprintf('\n===== 参考点误差检查（应接近 0） =====\n');
fprintf('ref idx %d: ex = %.6e, ey = %.6e, ez = %.6e\n', ...
    ref_idx, E_est_train(ref_idx,1), E_est_train(ref_idx,2), E_est_train(ref_idx,3));

%% =========================
% 10. 测试集误差场预测（保留，但这不是补偿验证）
% ==========================
num_test = numel(idx_test);

E_pred_test = zeros(num_test, 3);
P_actual_pred_test_rel = zeros(num_test, 3);

for i = 1:num_test
    E_pred_test(i,:) = (J_cell_test_rel{i} * theta_est).';
    P_actual_pred_test_rel(i,:) = P_theory_test_rel(i,:) + E_pred_test(i,:);
end

P_actual_pred_test = P_actual_pred_test_rel + P_ref;

l_pred_test = zeros(Ns, num_test);
for j = 1:Ns
    for i = 1:num_test
        l_pred_test(j,i) = norm(P_actual_pred_test_rel(i,:) - S_est_rel(j,:));
    end
end

%% =========================
% 11. 训练集误差评估
% ==========================
base_err = S_est_rel - S_true_rel;
point_err_train = P_actual_est_train_rel - P_actual_true_train_rel;
vol_err_diff_train = E_est_train - E_true_train;

R_res_train = zeros(Ns, num_train);
for j = 1:Ns
    for i = 1:num_train
        R_res_train(j,i) = norm(P_actual_est_train_rel(i,:) - S_est_rel(j,:)) - l_meas_train(j,i);
    end
end

fprintf('================ 训练集结果 ================\n');
fprintf('Final residual RMS (train) = %.6e\n', sqrt(mean(R_res_train(:).^2)));
fprintf('Final residual MAX (train) = %.6e\n', max(abs(R_res_train(:))));

fprintf('\n===== 基站标定误差统计（相对真值，仅仿真可见） =====\n');
fprintf('max abs base error = %.6e\n', max(abs(base_err(:))));
fprintf('rms base error     = %.6e\n', sqrt(mean(base_err(:).^2)));

fprintf('\n===== 训练集实际点标定误差统计 =====\n');
fprintf('max abs point error(train) = %.6e\n', max(abs(point_err_train(:))));
fprintf('rms point error(train)     = %.6e\n', sqrt(mean(point_err_train(:).^2)));

fprintf('\n===== 训练集误差恢复误差统计 =====\n');
fprintf('max abs volumetric error diff(train) = %.6e\n', max(abs(vol_err_diff_train(:))));
fprintf('rms volumetric error diff(train)     = %.6e\n', sqrt(mean(vol_err_diff_train(:).^2)));

fprintf('\n===== 参数辨识误差统计（相对真值，仅仿真可见） =====\n');
theta_diff = theta_est - theta_true;
fprintf('max abs theta error = %.6e\n', max(abs(theta_diff)));
fprintf('rms theta error     = %.6e\n', sqrt(mean(theta_diff.^2)));

%% =========================
% 12. 测试集误差场预测评估
% ==========================
point_pred_err_test = P_actual_pred_test_rel - P_actual_true_test_rel;
vol_pred_err_test = E_pred_test - E_true_test;
dist_pred_err_test = l_pred_test - l_meas_test;

fprintf('\n================ 测试集误差场预测结果 ================\n');
fprintf('Distance prediction RMS (test) = %.6e\n', sqrt(mean(dist_pred_err_test(:).^2)));
fprintf('Distance prediction MAX (test) = %.6e\n', max(abs(dist_pred_err_test(:))));

fprintf('Point prediction RMS (test)    = %.6e\n', sqrt(mean(point_pred_err_test(:).^2)));
fprintf('Point prediction MAX (test)    = %.6e\n', max(abs(point_pred_err_test(:))));

fprintf('Volumetric prediction RMS (test)= %.6e\n', sqrt(mean(vol_pred_err_test(:).^2)));
fprintf('Volumetric prediction MAX (test)= %.6e\n', max(abs(vol_pred_err_test(:))));
%% =========================
% 13. 真正的补偿效果验证
% 目标位姿 --(辨识参数IK)--> q_cmd --(真实参数FK)--> 实际位姿
% ==========================
[deta_q_est, deta_l_est, deta_a_est, deta_b_est, deta_theta_b_est, deta_theta_c_est] = ...
    unpack_theta_vector(theta_est);

q_cmd_test = zeros(num_test, 3);
pose_real_from_comp = zeros(num_test, 6);   % [x,y,z,tx,ty,tz]
pose_desired_test   = zeros(num_test, 6);   % 目标位姿，用于比较

z_err_comp  = zeros(num_test,1);
tx_err_comp = zeros(num_test,1);
ty_err_comp = zeros(num_test,1);

% 如果你想比较 q 的差异，也可以记录真实参数下达到目标位姿所需的 q_true_ref
q_true_ref_test = zeros(num_test, 3);
q_cmd_minus_q_true = zeros(num_test, 3);

for i = 1:num_test
    z_d       = pose_test(i).z;
    theta_x_d = pose_test(i).theta_x;
    theta_y_d = pose_test(i).theta_y;
    TL_d      = pose_test(i).TL;

    % ---- 1) 用辨识参数做逆运动学，得到补偿输入 ----
    [~, q_cmd] = inverse_kinematics_with_error( ...
        z_d, theta_x_d, theta_y_d, R, r, l, ...
        deta_q_est, deta_l_est, deta_a_est, deta_b_est, ...
        deta_theta_b_est, deta_theta_c_est, TL_d);
    % [~, q_cmd] = inverse_kinematics_with_error( ...
    %     z_d, 0, 0, R, r, l, ...
    %     deta_q_est, deta_l_est, deta_a_est, deta_b_est, ...
    %     deta_theta_b_est, deta_theta_c_est, TL_d);

    q_cmd = q_cmd(:).';
    q_cmd_test(i,:) = q_cmd(1,1:3);

    % ---- 2) 用真实参数做正运动学，得到真实执行结果 ----
    initial_guess = [0, 0, z_d, theta_x_d, theta_y_d, 0];  
    [x_r, y_r, z_r, tx_r, ty_r, tz_r] = forward_kinematics_with_error( ...
        q_cmd.', R, r, l, initial_guess, ...
        deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
        deta_theta_b_true, deta_theta_c_true);

    pose_real_from_comp(i,:) = [x_r, y_r, z_r, tx_r, ty_r, tz_r];

    % ---- 3) 目标位姿 ----
    pose_desired_test(i,:) = [0, 0, z_d, theta_x_d, theta_y_d, 0];

    % ---- 4) 补偿后残余误差 ----
    z_err_comp(i)  = z_r  - z_d;
    tx_err_comp(i) = tx_r - theta_x_d;
    ty_err_comp(i) = ty_r - theta_y_d;

    % ---- 5) 可选：真实参数下的参考输入 ----
    [~, q_true_ref] = inverse_kinematics_with_error( ...
        z_d, theta_x_d, theta_y_d, R, r, l, ...
        deta_q_true, deta_l_true, deta_a_true, deta_b_true, ...
        deta_theta_b_true, deta_theta_c_true, TL_d);

    q_true_ref = q_true_ref(:).';
    q_true_ref_test(i,:) = q_true_ref(1,1:3);
    q_cmd_minus_q_true(i,:) = q_cmd(1,1:3) - q_true_ref(1,1:3);
end

%% =========================
% 14. 补偿效果统计
% ==========================
pose_err_comp = pose_real_from_comp - pose_desired_test;

fprintf('\n================ 测试集补偿效果验证 ================\n');

fprintf('z residual RMS  = %.6e\n', sqrt(mean(z_err_comp.^2)));
fprintf('z residual MAX  = %.6e\n', max(abs(z_err_comp)));

fprintf('tx residual RMS = %.6e\n', sqrt(mean(tx_err_comp.^2)));
fprintf('tx residual MAX = %.6e\n', max(abs(tx_err_comp)));

fprintf('ty residual RMS = %.6e\n', sqrt(mean(ty_err_comp.^2)));
fprintf('ty residual MAX = %.6e\n', max(abs(ty_err_comp)));

fprintf('\nq_cmd - q_true_ref 统计（仅仿真可见）\n');
fprintf('q diff RMS = %.6e\n', sqrt(mean(q_cmd_minus_q_true(:).^2)));
fprintf('q diff MAX = %.6e\n', max(abs(q_cmd_minus_q_true(:))));

%% =========================
% 15. 可选：如果你认为 x,y,theta_z 理论值应为 0，也可统计
% ==========================
x_err_comp  = pose_err_comp(:,1);
y_err_comp  = pose_err_comp(:,2);
tz_err_comp = pose_err_comp(:,6);

fprintf('\nx residual RMS  = %.6e\n', sqrt(mean(x_err_comp.^2)));
fprintf('x residual MAX  = %.6e\n', max(abs(x_err_comp)));

fprintf('y residual RMS  = %.6e\n', sqrt(mean(y_err_comp.^2)));
fprintf('y residual MAX  = %.6e\n', max(abs(y_err_comp)));

fprintf('tz residual RMS = %.6e\n', sqrt(mean(tz_err_comp.^2)));
fprintf('tz residual MAX = %.6e\n', max(abs(tz_err_comp)));

%% =========================
% 16. 原有刚体配准分析（保留）
% ==========================
X_est_test  = [S_est; P_actual_pred_test];
X_true_test = [S_true; P_actual_true_test];

[X_aligned_test, R_align, t_align] = rigid_align_3d(X_est_test, X_true_test);

S_est_aligned_test = X_aligned_test(1:Ns, :);
P_est_aligned_test = X_aligned_test(Ns+1:end, :);

errS_align_test = vecnorm(S_est_aligned_test - S_true, 2, 2);
errP_align_test = vecnorm(P_est_aligned_test - P_actual_true_test, 2, 2);

fprintf('\n===== 测试集刚体配准后误差（仿真辅助分析） =====\n');
fprintf('Base  RMS error = %.6e\n', sqrt(mean(errS_align_test.^2)));
fprintf('Point RMS error = %.6e\n', sqrt(mean(errP_align_test.^2)));
fprintf('Base  MAX error = %.6e\n', max(errS_align_test));
fprintf('Point MAX error = %.6e\n', max(errP_align_test));

%% =========================
% 17. 结构保持误差（测试集）
% ==========================
PP_err_test = [];
for i = 1:num_test
    for k = i+1:num_test
        d_est  = norm(P_actual_pred_test(i,:) - P_actual_pred_test(k,:));
        d_true = norm(P_actual_true_test(i,:) - P_actual_true_test(k,:));
        PP_err_test(end+1,1) = d_est - d_true;
    end
end

fprintf('\n===== 测试集点-点距离误差统计 =====\n');
fprintf('PP RMS (test) = %.6e\n', sqrt(mean(PP_err_test.^2)));
fprintf('PP MAX (test) = %.6e\n', max(abs(PP_err_test)));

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
% 18. 可视化
% ==========================
figure;
plot3(P_actual_true_train(:,1), P_actual_true_train(:,2), P_actual_true_train(:,3), ...
    'r.', 'DisplayName', '训练集真实点'); hold on;
plot3(P_actual_est_train(:,1), P_actual_est_train(:,2), P_actual_est_train(:,3), ...
    'gx', 'DisplayName', '训练集标定点');
plot3(P_actual_true_test(:,1), P_actual_true_test(:,2), P_actual_true_test(:,3), ...
    'bo', 'DisplayName', '测试集真实点');
plot3(P_actual_pred_test(:,1), P_actual_pred_test(:,2), P_actual_pred_test(:,3), ...
    'k+', 'DisplayName', '测试集误差场预测点');
grid on; axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
legend;
title('训练集标定 + 测试集误差场预测');

figure;
subplot(3,1,1);
plot(E_true_test(:,1), 'b-o', 'DisplayName', '真实'); hold on;
plot(E_pred_test(:,1), 'r--x', 'DisplayName', '预测');
ylabel('\DeltaX'); legend; grid on;

subplot(3,1,2);
plot(E_true_test(:,2), 'b-o'); hold on;
plot(E_pred_test(:,2), 'r--x');
ylabel('\DeltaY'); grid on;

subplot(3,1,3);
plot(E_true_test(:,3), 'b-o'); hold on;
plot(E_pred_test(:,3), 'r--x');
ylabel('\DeltaZ'); xlabel('测试点序号'); grid on;
sgtitle('测试集空间误差场预测效果');

%% =========================
% 19. 补偿后残余位姿误差可视化
% ==========================
figure('Name','补偿后残余位姿误差','Color','w');

subplot(3,1,1);
plot(z_err_comp, 'o-','LineWidth',1.2);
ylabel('z residual'); grid on;
title('补偿后残余误差');

subplot(3,1,2);
plot(rad2deg(tx_err_comp), 's-','LineWidth',1.2);
ylabel('\theta_x residual (deg)'); grid on;

subplot(3,1,3);
plot(rad2deg(ty_err_comp), 'd-','LineWidth',1.2);
ylabel('\theta_y residual (deg)'); xlabel('测试点序号'); grid on;

%% =========================
% 20. 可视化：配准后测试集点与真实点对比
% ==========================
figure('Name','配准后测试集点与真实点对比','Color','w');

subplot(1,2,1);
plot3(S_true(:,1), S_true(:,2), S_true(:,3), ...
    'ro', 'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', '真实基站'); hold on;
plot3(S_est_aligned_test(:,1), S_est_aligned_test(:,2), S_est_aligned_test(:,3), ...
    'bx', 'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', '配准后基站');

for j = 1:size(S_true,1)
    plot3([S_true(j,1), S_est_aligned_test(j,1)], ...
          [S_true(j,2), S_est_aligned_test(j,2)], ...
          [S_true(j,3), S_est_aligned_test(j,3)], ...
          'k--', 'LineWidth', 1);
end

grid on; axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
title('基站：真实值 vs 配准后估计值');
legend('Location','best');

subplot(1,2,2);
plot3(P_actual_true_test(:,1), P_actual_true_test(:,2), P_actual_true_test(:,3), ...
    'ro', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', '真实测试点'); hold on;
plot3(P_est_aligned_test(:,1), P_est_aligned_test(:,2), P_est_aligned_test(:,3), ...
    'bx', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', '配准后预测点');

for i = 1:size(P_actual_true_test,1)
    plot3([P_actual_true_test(i,1), P_est_aligned_test(i,1)], ...
          [P_actual_true_test(i,2), P_est_aligned_test(i,2)], ...
          [P_actual_true_test(i,3), P_est_aligned_test(i,3)], ...
          'k-', 'LineWidth', 0.8);
end

grid on; axis equal;
xlabel('X'); ylabel('Y'); zlabel('Z');
title('测试点：真实值 vs 配准后预测值');
legend('Location','best');

sgtitle('刚体配准后几何重构效果');
% ===== 找到零姿态样本 =====
tol_ang = 1e-12;
idx_zero = [];

for i = 1:numel(pose_train)
    if abs(pose_train(i).theta_x) < tol_ang && abs(pose_train(i).theta_y) < tol_ang
        idx_zero(end+1) = i; %#ok<AGROW>
    end
end

if isempty(idx_zero)
    error('训练集中没有 theta_x=0 且 theta_y=0 的样本，无法定义新的零姿态机床坐标系。');
end

% ===== 构造零姿态下的实际点和理论点 =====
P_actual_zero = P_actual_est_train(idx_zero, :);   % 标定后的实际点
P_theory_zero = P_theory_train(idx_zero, :);       % 理论点
P_actual_zero1 = P_actual_zero(1, :)-P_actual_zero(2, :);
P_theory_zero1 = P_theory_zero(1, :)-P_theory_zero(2, :);
% ===== 求刚体变换：理论点 ≈ R0 * 实际点 + t0 =====
[R0, t0] = best_fit_transform(P_actual_zero1, P_theory_zero1);
[X_aligned_test, R_align, t_align] = rigid_align_3d(P_actual_pred_test, P_actual_true_test);
R0 = rotation_matrix_from_vectors(P_actual_zero1, P_theory_zero1);
RR=R0*R_align
fprintf('\n===== 新机床坐标系变换 =====\n');
disp('R0 = ');
disp(R0);
disp('t0 = ');
disp(t0);

% ===== 把训练集所有点映射到新机床坐标系 =====
P_actual_est_train_new = (R0 * P_actual_est_train')' +t_align';
P_actual_est_train_new1 = (R_align * P_actual_est_train')'+t_align' ;
% ===== 看零姿态下的新误差 =====
fprintf('\n===== 新坐标系下，零姿态样本误差 =====\n');
for k = 1:numel(idx_zero)
    i = idx_zero(k);
    E_new = P_actual_est_train_new(i,:) - P_theory_train(i,:);
    E_new1 = P_actual_est_train_new1(i,:) - P_theory_train(i,:);
    fprintf('idx %d: ex=%.6e, ey=%.6e, ez=%.6e\n', i, E_new(1), E_new(2), E_new(3));
    fprintf('idx %d: ex=%.6e, ey=%.6e, ez=%.6e\n', i, E_new1(1), E_new1(2), E_new1(3));
end
fprintf('\n===== 训练集所有点误差 =====\n');
E_train = P_actual_est_train_new - P_actual_true_train;

for i = 1:size(E_train,1)
    fprintf(['train idx %d: theta_x = %.6f, theta_y = %.6f, ', ...
             'ex = %.6e, ey = %.6e, ez = %.6e\n'], ...
             i, pose_train(i).theta_x, pose_train(i).theta_y, ...
             E_train(i,1), E_train(i,2), E_train(i,3));
end