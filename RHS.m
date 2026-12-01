function [F, DFDU, DFDP] = RHS(u, p, L)

% Right-hand side
F = p(1)*L*u - p(2)*u + 2*u.^3 - u.^5;

% Jacobian
N = length(u);

if nargout > 1
    DFDU = p(1)*L + spdiags( -p(2) + 6*u.^2 - 5*u.^4, 0, N, N);
end

if nargout > 2
    h = 1e-10;
    m = length(p);
    DFDP = zeros(N, m);
    for j=1:m
        p0 = p;
        p0(j) = p(j) + h;
        Fp = RHS(u, p0, L);
        DFDP(:, j) = (Fp-F)/h;
    end
end

end
