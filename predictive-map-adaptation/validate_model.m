clear; clc;

addpath('functions');
parameters;

tol = 1e-10;

N = P.N;
one = ones(N,1);

T_old = ring_transition(N, P.p_old);
T_new = ring_transition(N, P.p_new);

%% Transition matrices and exact successor representations

for T = {T_old, T_new, ring_transition(N,0.5)}

    Tmat = T{1};

    % Nonnegative transition probabilities
    assert(all(Tmat(:) >= 0));

    % Row and column sums equal one
    assert(norm(Tmat*one-one, inf) < tol);
    assert(norm(one'*Tmat-one', inf) < tol);

    for gamma = P.gammas

        M = exact_sr(Tmat, gamma);

        % Exact SR fixed-point equation
        assert(norm((eye(N)-gamma*Tmat)*M-eye(N), 'fro') < tol);

        % Nonnegative SR entries
        assert(min(M(:)) >= -tol);

        % Correct discounted occupancy
        assert(norm(M*one-one/(1-gamma), inf) < tol);

    end

end

%% Direction reversal and constant Fourier mode

for gamma = P.gammas

    M_old = exact_sr(T_old, gamma);
    M_new = exact_sr(T_new, gamma);

    % Reversing the bias transposes the exact SR
    assert(norm(M_old'-M_new, 'fro') < tol);

    % Constant mode is absent from the initial reversal error
    assert(norm(one'*(M_old-M_new), inf) < tol);

end

%% Validate sampled TD updates

eta = P.defaultEta;
gamma = P.defaultGamma;

M_old = exact_sr(T_old, gamma);
M_new = exact_sr(T_new, gamma);

rng(P.seed, 'twister');

[E, A, F, M_final] = td_reversal(P.p_new, M_old, M_new, gamma, eta, 1);

% Repeat the same trajectory using the explicit TD equation
rng(P.seed, 'twister');

s = randi(N);
M_check = M_old;

for t = 1:N

    if rand < P.p_new
        j = mod(s, N)+1;
    else
        j = mod(s-2, N)+1;
    end

    e = zeros(1,N);
    e(s) = 1;

    M_check(s,:) = (1-eta)*M_check(s,:) + eta*(e+gamma*M_check(j,:));

    s = j;

end

% Verify the sampled update
assert(norm(M_final-M_check, 'fro') < tol);

% Row sums and nonnegativity are preserved
assert(norm(M_final*one-one/(1-gamma), inf) < tol);
assert(min(M_final(:)) >= -tol);

% Verify recorded measurements
assert(abs(E(end)-norm(M_check-M_new, 'fro')) < tol);
assert(abs(A(end)-field_asymmetry(M_check)) < tol);

assert(norm(F(:,end)-M_check(:,floor(N/2)+1)) < tol);

% Check expected asymmetry properties
assert(abs(field_asymmetry(M_old)+field_asymmetry(M_new)) < tol);

assert(abs(field_asymmetry( ...
    exact_sr(ring_transition(N,0.5),gamma))) < tol);

%% Verify the saved simulations and Fourier predictions

D = load('results/deterministic_results.mat');
S = load('results/sampled_results.mat');

assert(isequal(D.P,P) && isequal(S.P,P));

assert(isequal(D.n,S.n) && isequal(D.n,(0:P.nSteps)'));

assert(all(isfinite(S.E_sampled(:))) ...
    && all(S.E_sampled(:) >= 0));

assert(all(isfinite(S.A_default(:))) ...
    && all(isfinite(S.F_default(:))));

for i = 1:numel(P.etas)

    for j = 1:numel(P.gammas)

        E = D.E_numeric(:,i,j);
        Ef = D.E_fourier(:,i,j);

        % Exact Fourier and numerical trajectories agree
        assert(max(abs(E-Ef))/E(1) < tol);

        % Deterministic error decreases
        assert(all(diff(E) <= tol*E(1)));

        % Constant Fourier mode is absent
        assert(D.modeWeight(1,i,j) == 0);

        % All modes are stable
        assert(all(D.qAbs(:,i,j) < 1));

        % Sampled and deterministic initial errors agree
        assert(all(abs(S.E_sampled(1,:,i,j)-E(1)) < tol));

    end

end

fprintf('All validation checks passed.\n');
