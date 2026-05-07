function P_est = calibrate_point_from_bases(S_est, l_i, P_init)

x0 = P_init(:);
obj = @(x) point_obj(x, S_est, l_i);

opts = optimoptions('lsqnonlin', ...
    'Display', 'off', ...
    'Algorithm', 'levenberg-marquardt', ...
    'MaxIterations', 1000, ...
    'MaxFunctionEvaluations', 2e5, ...
    'FunctionTolerance', 1e-12, ...
    'StepTolerance', 1e-12);

x = lsqnonlin(obj, x0, [], [], opts);
P_est = x(:).';
end

function r = point_obj(x, S_est, l_i)
P = x(:).';
Ns = size(S_est,1);
r = zeros(Ns,1);

for j = 1:Ns
    r(j) = norm(P - S_est(j,:)) - l_i(j);
end
end