function [E, q, d] = spectral_recovery(N, p_old, p_new, gamma, eta, n)

% Eigenvalues of the old and new transition matrices
k = 0:N-1;
theta = 2*pi*k/N;

lambda_old = cos(theta) + 1i*(2*p_old-1)*sin(theta);
lambda_new = cos(theta) + 1i*(2*p_new-1)*sin(theta);

% Initial error eigenvalues and update multipliers
d = 1./(1-gamma*lambda_old) - 1./(1-gamma*lambda_new);
q = 1 - eta*(1-gamma*lambda_new);

% Exact Frobenius error from the orthonormal Fourier basis
E = sqrt((abs(q).^(2*n(:))) * abs(d(:)).^2);

end