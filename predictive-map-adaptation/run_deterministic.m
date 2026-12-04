clear; clc;

addpath('functions');
parameters;

n = (0:P.nSteps)';
nEta = numel(P.etas);
nGamma = numel(P.gammas);

T_old = ring_transition(P.N, P.p_old);
T_new = ring_transition(P.N, P.p_new);

% Store recovery trajectories and spectral results
E_numeric = zeros(numel(n), nEta, nGamma);
E_fourier = zeros(size(E_numeric));

qAbs = zeros(P.N, nEta, nGamma);
modeWeight = zeros(size(qAbs));

tau_naive = zeros(nEta, nGamma);
tau_constant = zeros(nEta, nGamma);
tau_active = zeros(nEta, nGamma);
tau_measured = zeros(nEta, nGamma);

max_curve_error = zeros(nEta, nGamma);

for j = 1:nGamma

    gamma = P.gammas(j);

    M_old = exact_sr(T_old, gamma);
    M_new = exact_sr(T_new, gamma);

    for i = 1:nEta

        eta = P.etas(i);

        % Exact Fourier prediction
        [E, q, d] = spectral_recovery(P.N, P.p_old, P.p_new, gamma, eta, n);

        E_fourier(:,i,j) = E;
        qAbs(:,i,j) = abs(q(:));
        modeWeight(:,i,j) = abs(d(:)).^2;

        % Identify the slowest two distinct active multiplier magnitudes
        active = abs(d) > 1e-12*max(abs(d));
        rates = abs(q(active));

        rho = max(rates);
        rho2 = max(rates(rates < rho-1e-12));

        gap = log(rho/rho2);

        % Select the late-time fitting interval
        fitStart = ceil(3/gap);
        fitEnd = ceil(5/gap);

        nLong = max(P.nSteps, fitEnd);

        E_long = deterministic_reversal(T_new, M_old, M_new, gamma, eta, nLong);

        E_numeric(:,i,j) = E_long(1:numel(n));

        % Predicted decay times
        tau_naive(i,j) = 1/(eta*(1-gamma));
        tau_constant(i,j) = -1/log(abs(q(1)));
        tau_active(i,j) = -1/log(rho);

        % Measured late-time decay
        fitN = (fitStart:fitEnd)';

        fit = polyfit(fitN, log(E_long(fitN+1)/E_long(1)), 1);

        tau_measured(i,j) = -1/fit(1);

        % Maximum discrepancy relative to the initial raw error
        max_curve_error(i,j) = max(abs(E_numeric(:,i,j)-E))/E(1);

        assert(max_curve_error(i,j) < 1e-10, 'Numerical and Fourier recovery curves disagree.');

        fprintf('eta=%.2f, gamma=%.2f: curve error %.2e\n', eta, gamma, max_curve_error(i,j));

    end

end

% Save results
if ~exist('results', 'dir')
    mkdir('results');
end

save('results/deterministic_results.mat', 'P', 'n', ...
    'E_numeric', 'E_fourier', 'qAbs', 'modeWeight', ...
    'tau_naive', 'tau_constant', 'tau_active', ...
    'tau_measured', 'max_curve_error');