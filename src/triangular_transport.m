function [Phi_b, Phi_c] = triangular_transport(w, t, tp)
% Analytic transport function per site of the anisotropic triangular lattice.
% Geometry as in dos_test.jl: t' bond along x (C[±1,0] = -t'), t on the other two bonds.
%   Phi_b : along x (the t' bond)  = Phi_pp/4
%   Phi_c : along y                = 3*Phi_qq/4
% Zero outside the band. Needs ellipticPi (Symbolic Math Toolbox). tp must be nonzero.
% Inaccurate within ~1e-4 of w = 2*tp (NaN exactly there).

Phi_b = zeros(size(w)); Phi_c = Phi_b;

s2 = t^2 + 2*tp^2 - tp*w;
s  = sqrt(max(s2, 0));
u_p = ((t + s)/(2*tp)).^2;
u_m = ((t - s)/(2*tp)).^2;
in = s2 > 0 & u_m < 1;                 % inside the band

w = w(in); u_p = u_p(in); u_m = u_m(in);
a = max(u_p, 1);
b = min(u_p, 1);
c = u_m;

k_sq = a.*(b - c)./(b.*(a - c));
n    = 1 - c./b;
N    = 1./(2*pi^2*abs(tp)*sqrt(b.*(a - c)));

[K, E] = ellipke(k_sq);               % parameter m = k^2, like Elliptic.jl
P = ellipticPi(n, k_sq);              % complete Pi(n|m)

J_0 = K;
J_1 = c.*P;
J_2 = c.^2 .* (n.*E + (k_sq - n).*K + (2*n.*k_sq + 2*n - n.^2 - 3*k_sq).*P) ...
      ./ (2*(n - 1).*(k_sq - n));

Phi_pp = N.*(-48*tp^2*J_2 + 16*(t^2 + 2*tp^2)*J_1 - (w - 2*tp).*(w + 6*tp).*J_0);
Phi_qq = N.*(-16*tp^2*J_2 + 8*(2*t^2 + 2*tp^2 - tp*w).*J_1 - (w - 2*tp).^2.*J_0);

Phi_b(in) = Phi_pp/4;
Phi_c(in) = 3*Phi_qq/4;
end
