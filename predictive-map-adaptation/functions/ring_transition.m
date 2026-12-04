function T = ring_transition(N, p)

T = zeros(N);

for i = 1:N
    right = mod(i, N) + 1;
    left = mod(i-2, N) + 1;

    T(i, right) = p;
    T(i, left) = 1-p;
end

end