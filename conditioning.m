function M = chebToMono(n)
    % Column k+1 holds the monomial coefficients (ascending powers of s)
    % of the shifted Chebyshev polynomial T_k(2s - 1), k = 0..n.
    M = zeros(n+1);
    M(1,1) = 1;                              % T_0 = 1
    M(1:2,2) = [-1; 2];                      % T_1 = 2s - 1
    for k = 2:n
        xs = 2*[0; M(1:end-1,k)] - M(:,k);   % (2s - 1) * T_{k-1}
        M(:,k+1) = 2*xs - M(:,k-1);          % T_k = 2(2s-1)T_{k-1} - T_{k-2}
    end
end

M    = chebToMono(5);
Mblk = kron(eye(K), M);          % one 6x6 block per segment

Aeq_cheb = Aeq * Mblk;
fprintf('cond(Aeq):  monomial %.1e   Chebyshev %.1e\n', cond(Aeq), cond(Aeq_cheb));

% Optional: the full KKT matrix, which combines cost and constraints
H_cheb = Mblk' * H * Mblk;
m = size(Aeq, 1);
KKT      = [H,      Aeq';      Aeq,      zeros(m)];
KKT_cheb = [H_cheb, Aeq_cheb'; Aeq_cheb, zeros(m)];
fprintf('cond(KKT):  monomial %.1e   Chebyshev %.1e\n', cond(KKT), cond(KKT_cheb));