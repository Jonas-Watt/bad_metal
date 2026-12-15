function rho = triangular_dos(w, t, tp)
% Analytic DOS per site of the anisotropic triangular lattice
% (t on two bonds, t' on the third). Zero outside the band. tp must be nonzero.
% Only needs ellipke (base MATLAB).

rho = zeros(size(w));

s2 = t^2 + 2*tp^2 - tp*w;
s  = sqrt(max(s2, 0));
u_p = ((t + s)/(2*tp)).^2;
u_m = ((t - s)/(2*tp)).^2;
in = s2 > 0 & u_m < 1;                 % inside the band

u_p = u_p(in); u_m = u_m(in);
a = max(u_p, 1);
b = min(u_p, 1);
c = u_m;

% complementary parameter 1 - k^2, computed directly: near the van Hove energy
% w = 2*tp it is below double precision, so k^2 itself would round to 1 (K = Inf)
m1 = c.*(a - b)./(b.*(a - c));
N  = 1./(2*pi^2*abs(tp)*sqrt(b.*(a - c)));

K = inf(size(m1));                     % K diverges only exactly at the van Hove point
pos = m1 > 0;
K(pos) = pi ./ (2*agm(sqrt(m1(pos))));   % K(m) = pi / (2 AGM(1, sqrt(1-m)))

rho(in) = N.*K;
end

function g = agm(y)
% arithmetic-geometric mean AGM(1, y), elementwise, y > 0
x = ones(size(y));
for it = 1:60
    xn = (x + y)/2;
    y  = sqrt(x.*y);
    x  = xn;
    if all(abs(x - y) <= 4*eps(x)), break, end
end
g = x;
end
