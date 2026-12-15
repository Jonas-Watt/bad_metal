# Closed forms of dos_test.jl (anisotropic triangular lattice: t on two bonds, t' on
# the third) as plain functions of (ω, t, tprime). Valid inside the band only.

using Elliptic

function tri_params(ω, t, tprime)
    s = √(t^2 + 2tprime^2 - tprime*ω)
    u_p = ((t + s)/(2tprime))^2
    u_m = ((t - s)/(2tprime))^2
    a = max(u_p, 1)
    b = min(u_p, 1)
    c = u_m
    k_sq = a*(b - c)/(b*(a - c))
    n = 1 - c/b
    N = 1/(2pi^2*abs(tprime)*√(b*(a - c)))
    return c, k_sq, n, N
end

function dos_ana(ω, t, tprime)
    _, k_sq, _, N = tri_params(ω, t, tprime)
    return N*Elliptic.K(k_sq)
end

# returns (Φ_pp, Φ_qq); Cartesian Φ_xx = Φ_pp/4 (along t'), Φ_yy = 3Φ_qq/4,
# and dos_test.jl's Φ_xx_ana = (Φ_pp + Φ_qq)/4 (along a t-bond lattice vector)
function Φ_pp_qq(ω, t, tprime)
    c, k_sq, n, N = tri_params(ω, t, tprime)
    K = Elliptic.K(k_sq)
    E = Elliptic.E(k_sq)
    P = Elliptic.Π(n, pi/2, k_sq)
    J_0 = K
    J_1 = c*P
    J_2 = c^2*(n*E + (k_sq - n)*K + (2n*k_sq + 2n - n^2 - 3k_sq)*P)/(2(n - 1)*(k_sq - n))
    Φ_pp = N*(-48tprime^2*J_2 + 16(t^2 + 2tprime^2)*J_1 - (ω - 2tprime)*(ω + 6tprime)*J_0)
    Φ_qq = N*(-16tprime^2*J_2 + 8(2t^2 + 2tprime^2 - tprime*ω)*J_1 - (ω - 2tprime)^2*J_0)
    return Φ_pp, Φ_qq
end
