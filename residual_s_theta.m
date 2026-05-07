function r = residual_s_theta(x, P_theory, J_cell, l_meas, S_init, lambda_s, lambda_theta)

    [Ns, Np] = size(l_meas);

    % 解析变量
    S = reshape(x(1:3*Ns), [Ns, 3]);
    theta = x(3*Ns+1:end);

    % 根据 theta 生成所有点
    P = build_points_from_theta(P_theory, J_cell, theta);   % Np x 3

    % 1) 测距残差
    r_range = zeros(Ns * Np, 1);
    idx = 1;
    for j = 1:Ns
        Sj = S(j,:);
        for i = 1:Np
            Pi = P(i,:);
            r_range(idx) = norm(Sj - Pi) - l_meas(j,i);
            idx = idx + 1;
        end
    end

    % 2) 基站先验正则
    % sqrt(lambda_s) * (S - S_init)
    if lambda_s > 0
        r_s = sqrt(lambda_s) * (S(:) - S_init(:));
    else
        r_s = [];
    end

    % 3) 参数正则
    % sqrt(lambda_theta) * theta
    if lambda_theta > 0
        r_theta = sqrt(lambda_theta) * theta(:);
    else
        r_theta = [];
    end

    r = [r_range; r_s; r_theta];
end