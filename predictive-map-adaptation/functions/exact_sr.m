function M = exact_sr(T, gamma)

N = size(T, 1);
M = (eye(N) - gamma*T) \ eye(N);

end