function A = field_asymmetry(M)

N = size(M, 1);

% Find the peak of each place field
[~, peaks] = max(M, [], 1);

% Signed circular distance from each peak
d = mod((1:N)' - peaks + floor(N/2), N) - floor(N/2);

% Activity-weighted distance
A_fields = sum(d.*M, 1)./sum(M, 1);

% Average across all place fields
A = mean(A_fields);

end