clear; clc;

parameters;

D = load('results/deterministic_results.mat');
S = load('results/sampled_results.mat');

assert(isequal(D.P, P) && isequal(S.P, P) && isequal(D.n, S.n), ...
    'Saved results do not match the current parameters. Rerun simulations.');

n = S.n;

late = n >= (1-P.lateFraction)*n(end);

nEta = numel(P.etas);
nGamma = numel(P.gammas);

[ETA, GAMMA] = ndgrid(P.etas, P.gammas);

% Store measurements
recoveryTimes = nan(P.nRuns, nEta, nGamma);

recovery = nan(nEta, nGamma);
recoverySD = nan(nEta, nGamma);
reached = zeros(nEta, nGamma);

detRecovery = nan(nEta, nGamma);

rawFloor = zeros(nEta, nGamma);
normFloor = zeros(nEta, nGamma);

betweenSD = zeros(nEta, nGamma);
temporalSD = zeros(nEta, nGamma);

%% Recovery time and persistent error

for i = 1:nEta

    for j = 1:nGamma

        E = S.E_sampled(:,:,i,j);
        E_norm = E./E(1,:);

        E_det = D.E_numeric(:,i,j);

        % Deterministic recovery time
        idx = find(E_det/E_det(1) <= P.threshold, 1);

        if ~isempty(idx)
            detRecovery(i,j) = n(idx);
        end

        % First recorded threshold crossing in each independent walk
        for r = 1:P.nRuns

            idx = find(E_norm(:,r) <= P.threshold, 1);

            if ~isempty(idx)
                recoveryTimes(r,i,j) = n(idx);
            end

        end

        times = recoveryTimes(:,i,j);

        reached(i,j) = sum(~isnan(times));
        recovery(i,j) = mean(times, 'omitnan');

        if reached(i,j) >= 2
            recoverySD(i,j) = std(times, 'omitnan');
        end

        % Persistent error
        rawFloor(i,j) = mean(mean(E(late,:), 1));

        lateMeans = mean(E_norm(late,:), 1);
        normFloor(i,j) = mean(lateMeans);

        % Variability between and within walks
        betweenSD(i,j) = std(lateMeans);
        temporalSD(i,j) = mean(std(E_norm(late,:), 0, 1));

    end

end

if any(reached(:) < P.nRuns)
    warning(['Some walks did not reach the threshold. Recovery statistics are conditional on crossing.']);
end

% Main results table
results = table(ETA(:), GAMMA(:), detRecovery(:), recovery(:), ...
    recoverySD(:), reached(:), rawFloor(:), 100*normFloor(:), ...
    100*betweenSD(:), 100*temporalSD(:), ...
    'VariableNames', {'Eta','Gamma','DetRecovery','SampledRecovery', ...
    'RecoverySD','Reached','RawFloor','NormFloorPct', ...
    'BetweenSDpp','TemporalSDpp'});

results = sortrows(results, {'Eta','Gamma'});

%% Comparison of asymptotic decay-time predictions

err = @(tau) 100*abs(tau-D.tau_measured)./D.tau_measured;

naiveErr = err(D.tau_naive);
constantErr = err(D.tau_constant);
activeErr = err(D.tau_active);

spectralResults = table(ETA(:), GAMMA(:), D.tau_naive(:), ...
    D.tau_constant(:), D.tau_active(:), D.tau_measured(:), ...
    naiveErr(:), constantErr(:), activeErr(:), ...
    D.max_curve_error(:), ...
    'VariableNames', {'Eta','Gamma','TauNaive','TauConstant', ...
    'TauActive','TauMeasured','NaiveErrorPct', ...
    'ConstantErrorPct','ActiveErrorPct','MaxNormalizedCurveError'});

spectralResults = sortrows(spectralResults, {'Eta','Gamma'});

%% Default-condition asymmetry

% First crossing toward the new direction of asymmetry
crossTimes = nan(P.nRuns, 1);

for r = 1:P.nRuns

    idx = find(sign(S.A_new)*S.A_default(:,r) >= 0, 1);

    if ~isempty(idx)
        crossTimes(r) = n(idx);
    end

end

Amean = mean(S.A_default, 2);

idx = find(sign(S.A_new)*Amean >= 0, 1);

meanCurveCross = NaN;

if ~isempty(idx)
    meanCurveCross = n(idx);
end

defaultResults = struct('A_old', S.A_old, 'A_new', S.A_new, 'A_late', mean(Amean(late)), 'crossTimes', crossTimes, ...
    'meanCross', mean(crossTimes, 'omitnan'), 'sdCross', std(crossTimes, 'omitnan'), 'meanCurveCross', meanCurveCross);

% Initial reversal error for each discount factor
initialErrors = reshape(D.E_numeric(1,1,:), [], 1);

%% Display and save results

disp(results);
disp(spectralResults);

disp(table(P.gammas(:), initialErrors, 'VariableNames', {'Gamma','InitialRawError'}));

disp(defaultResults);

save('results/summary_results.mat', 'P', 'results', 'spectralResults', 'defaultResults', 'initialErrors', 'recoveryTimes');

writetable(results, 'results/recovery_summary.csv');
writetable(spectralResults, 'results/spectral_summary.csv');