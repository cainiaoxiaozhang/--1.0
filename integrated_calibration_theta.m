function [S_est, theta_est, P_est, resnorm, residual, exitflag, output] = ...
    integrated_calibration_theta(P_theory, J_cell, l_meas, S_init, theta_init, lambda_s, lambda_theta)

% 联合辨识:
%   - 基站位置 S_est
%   - 误差参数 theta_est
%
% 模型:
%   P_i(theta) = P_theory(i,:)' + J_i * theta
%   ||S_j - P_i(theta)|| = l_meas(j,i)

    if nargin < 6 || isempty(lambda_s)
        lambda_s = 0;
    end
    if nargin < 7 || isempty(lambda_theta)
        lambda_theta = 0;
    end

    [Np, dim] = size(P_theory);
    if dim ~= 3
        error('P_theory must be Np x 3.');
    end

    [Ns, Np2] = size(l_meas);
    if Np2 ~= Np
        error('l_meas size must be Ns x Np, matching P_theory.');
    end

    if size(S_init,1) ~= Ns || size(S_init,2) ~= 3
        error('S_init must be Ns x 3.');
    end

    m = length(theta_init);

    if length(J_cell) ~= Np
        error('J_cell must be a cell array with length Np.');
    end

    for i = 1:Np
        Ji = J_cell{i};
        if size(Ji,1) ~= 3 || size(Ji,2) ~= m
            error('Each J_cell{i} must be 3 x m.');
        end
    end

    % 优化变量:
    % x = [vec(S); theta]
    x0 = [S_init(:); theta_init(:)];

    fun = @(x) residual_s_theta(x, P_theory, J_cell, l_meas, S_init, lambda_s, lambda_theta);

    opts = optimoptions('lsqnonlin', ...
        'Display', 'iter', ...
        'MaxIterations', 300, ...
        'MaxFunctionEvaluations', 50000, ...
        'FunctionTolerance', 1e-12, ...
        'StepTolerance', 1e-12);

    [x_opt, resnorm, residual, exitflag, output] = lsqnonlin(fun, x0, [], [], opts);

    S_est = reshape(x_opt(1:3*Ns), [Ns, 3]);
    theta_est = x_opt(3*Ns+1:end);

    P_est = build_points_from_theta(P_theory, J_cell, theta_est);
end