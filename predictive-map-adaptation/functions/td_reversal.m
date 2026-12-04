function [E, A, F, M] = td_reversal(p_new, M_old, M_new, gamma, eta, nSteps)

N = size(M_old, 1);
center = floor(N/2) + 1;

M = M_old;
s = randi(N);

E = zeros(nSteps+1, 1);

if nargout >= 2
    A = zeros(nSteps+1, 1);
end

if nargout >= 3
    F = zeros(N, nSteps+1);
end

for n = 0:nSteps

    if n > 0

        % Simulate N transitions (one average update per state)
        for t = 1:N

            if rand < p_new
                j = mod(s, N) + 1;
            else
                j = mod(s-2, N) + 1;
            end

            % Update only the current row
            M(s,:) = M(s,:) + eta*(gamma*M(j,:) - M(s,:));
            M(s,s) = M(s,s) + eta;

            s = j;

        end

    end

    E(n+1) = norm(M-M_new, 'fro');

    if nargout >= 2
        A(n+1) = field_asymmetry(M);
    end

    if nargout >= 3
        F(:,n+1) = M(:,center);
    end

end

end
