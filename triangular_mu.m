function mu = triangular_mu(t, tp, n)
% Chemical potential of the non-interacting anisotropic triangular lattice at filling n.
%   mu = triangular_mu(t, tp)      half filling (n = 0.5 per spin, i.e. 1 electron per site)
%   mu = triangular_mu(t, tp, n)   solves  int_{band bottom}^{mu} rho(e) de = n,  0 < n < 1
% Uses triangular_dos.m. t > 0, tp nonzero (tp = 0 is the square lattice, mu = 0 at n = 0.5).

if nargin < 3, n = 0.5; end
if tp == 0
    error('tp = 0 is the square lattice; use mu = 0 at half filling.');
end

[lo, hi] = band_edges(t, tp);

% van Hove energies: log singularities, passed to integral as waypoints
vh = 2*tp;
if abs(tp) > t/2
    vh(end+1) = sign(tp)*4*t - 2*tp;
end
vh = unique(vh);                       % both coincide at |tp| = t

filling = @(mu) integral(@(e) triangular_dos(e, t, tp), lo, mu, ...
                         'Waypoints', vh(vh > lo & vh < mu), 'AbsTol', 1e-12);

mu = fzero(@(mu) filling(mu) - n, [lo, hi]);
end

function [lo, hi] = band_edges(t, tp)
% band bottom and top; rho(E; t, -t') = rho(-E; t, t') covers tp < 0
a = abs(tp);
lo = -4*t - 2*a;
if a < t/2
    hi = 4*t - 2*a;
else
    hi = 2*a + t^2/a;
end
if tp < 0
    [lo, hi] = deal(-hi, -lo);
end
end
