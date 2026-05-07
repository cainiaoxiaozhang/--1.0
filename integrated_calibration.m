function [S_est, P_est] = integrated_calibration(P_theory, l_meas, S_init, eps_base, max_iter)

Ns = size(l_meas, 1);
Np = size(l_meas, 2);

% 第一次：用理论点标定基站
S_est = zeros(Ns, 3);
for j = 1:Ns
    S_est(j,:) = calibrate_base_from_points(P_theory, l_meas(j,:), S_init(j,:));
end
P_temp = P_theory;
for iter = 1:max_iter
    % 用当前基站标定实际点
    P_est = zeros(Np, 3);
    for i = 1:Np
        P_est(i,:) = calibrate_point_from_bases(S_est, l_meas(:,i), P_temp(i,:));
    end
    

    % 再用实际点反标基站
    S_new = zeros(Ns, 3);
    for j = 1:Ns
        S_new(j,:) = calibrate_base_from_points(P_est, l_meas(j,:), S_est(j,:));
    end

    ds = sqrt(sum((S_new - S_est).^2, 2));
    dp = sqrt(sum((P_temp - P_est).^2, 2));
    fprintf('Integrated iter %d, max base update = %.6e\n', iter, max(ds));
    P_temp=P_est;

    S_est = S_new;

    if all(ds <= eps_base) 
        if all(dp <= eps_base)
            break;
        end
    end
end

% 最终再标一次点
P_est = zeros(Np, 3);
for i = 1:Np
    P_est(i,:) = calibrate_point_from_bases(S_est, l_meas(:,i), P_temp(i,:));
end
end
