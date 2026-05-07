function l_meas = simulate_laserbar_measurement(S_true, L_true, P_actual, noise_sigma)
Ns = size(S_true, 1);
Np = size(P_actual, 1);

l_meas = zeros(Ns, Np);

for j = 1:Ns
    for i = 1:Np
        dij = norm(P_actual(i,:) - S_true(j,:));
        l_meas(j,i) = dij - L_true(j) + noise_sigma * randn();
    end
end
end