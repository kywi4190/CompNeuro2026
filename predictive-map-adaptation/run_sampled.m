clear; clc;

addpath('functions');
parameters;

rng(P.seed, 'twister');

n = (0:P.nSteps)';
nEta = numel(P.etas);
nGamma = numel(P.gammas);

iDefault = find(P.etas == P.defaultEta, 1);
jDefault = find(P.gammas == P.defaultGamma, 1);

assert(~isempty(iDefault) && ~isempty(jDefault), 'Default condition must be in the parameter sweep.');

T_old = ring_transition(P.N, P.p_old);
T_new = ring_transition(P.N, P.p_new);

% Store results
E_sampled = zeros(numel(n), P.nRuns, nEta, nGamma);

A_default = zeros(numel(n), P.nRuns);
F_default = zeros(P.N, numel(n), P.nRuns);

% Run parameter sweep
for i = 1:nEta

    for j = 1:nGamma

        eta = P.etas(i);
        gamma = P.gammas(j);

        M_old = exact_sr(T_old, gamma);
        M_new = exact_sr(T_new, gamma);

        isDefault = i == iDefault && j == jDefault;

        % Exact references for the default-condition figure
        if isDefault
            A_old = field_asymmetry(M_old);
            A_new = field_asymmetry(M_new);
            F_new = M_new(:,floor(P.N/2)+1);
        end

        for r = 1:P.nRuns

            if isDefault

                [E_sampled(:,r,i,j), A_default(:,r), F_default(:,:,r)] = ...
                    td_reversal(P.p_new, M_old, M_new, gamma, eta, P.nSteps);

            else

                E_sampled(:,r,i,j) = td_reversal(P.p_new, M_old, M_new, gamma, eta, P.nSteps);

            end

        end

        fprintf('Completed eta=%.2f, gamma=%.2f\n', eta, gamma);

    end

end

% Save results
if ~exist('results', 'dir')
    mkdir('results');
end

save('results/sampled_results.mat', 'P', 'n', 'E_sampled', ...
    'A_default', 'F_default', 'A_old', 'A_new', 'F_new');