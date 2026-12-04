function E = deterministic_reversal(T_new, M_old, M_new, gamma, eta, nSteps)

N = size(T_new, 1);
Q = sparse((1-eta)*eye(N) + eta*gamma*T_new);

% Initial error
D = M_old - M_new;

E = zeros(nSteps+1, 1);
E(1) = norm(D, 'fro');

% Update error at each iteration
for n = 1:nSteps
    D = Q*D;
    E(n+1) = norm(D, 'fro');
end

end