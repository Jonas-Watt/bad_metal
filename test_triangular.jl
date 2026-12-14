# Tests for the (anisotropic) triangular-lattice DOS and transport function in AutoBZ.
#
# Run from this folder:   julia --project=. test_triangular.jl
#
# Lattice: a1 = (1, 0), a2 = (1/2, √3/2). Hoppings
#   t1 on σ1 = ±a1,  t2 on σ2 = ±a2,  t3 on σ3 = ±(a2 - a1)
#   ε(k) = -2[t1 cos k1 + t2 cos k2 + t3 cos(k2 - k1)],   k_i = k·a_i
#
# Reference numbers marked "triangle method" were computed independently in Python
# (linear triangle method, 800×800 grid) and are accurate to ~1e-3 relative.
#
# The @info lines print the ratio AutoBZ / expected, so if a test fails by a constant
# factor (e.g. (2π)^2 or the BZ area) you can see it is a normalisation convention.

using Test, LinearAlgebra, OffsetArrays, StaticArrays, SpecialFunctions
using AutoBZ

const S3 = sqrt(3.0)

# ---------------------------------------------------------------------------
# model construction
# ---------------------------------------------------------------------------
function triangular_series(t1, t2, t3; matrix=false)
    T = matrix ? SMatrix{1,1,Float64,1} : Float64
    wrap(x) = matrix ? SMatrix{1,1,Float64,1}(x) : x
    C = OffsetArray(zeros(T, 3, 3), -1:1, -1:1)
    C[1, 0]  = C[-1, 0] = wrap(-t1)    # σ1
    C[0, 1]  = C[0, -1] = wrap(-t2)    # σ2
    C[-1, 1] = C[1, -1] = wrap(-t3)    # σ3
    return FourierSeries(C, period=2pi)
end

ε_exact(k1, k2, t1, t2, t3) = -2 * (t1 * cos(k1) + t2 * cos(k2) + t3 * cos(k2 - k1))

function dos_function(t1, t2, t3; η=1e-4, alg=IAI())
    H = triangular_series(t1, t2, t3)
    bz = load_bz(FBZ(2), Diagonal(collect(AutoBZ.period(H))))
    solver = DOSSolver(EtaSelfEnergy(η), HamiltonianInterp(AutoBZ.Freq2RadSeries(H)), bz, alg; ω=0.0)
    return ω -> (AutoBZ.update_dos!(solver; ω); real(solve!(solver).value))
end

function velocity_setup(t1, t2, t3)
    H = triangular_series(t1, t2, t3; matrix=true)
    A = SMatrix{2,2,Float64,4}(1.0, 0.0, 0.5, S3 / 2)   # column-major: columns a1, a2
    bz = load_bz(FBZ(2), A)
    hv = GradientVelocityInterp(HamiltonianInterp(AutoBZ.Freq2RadSeries(H)), bz.A;
                                gauge=AutoBZ.Hamiltonian(), coord=AutoBZ.Cartesian())
    # AutoBZ returns the raw integral ∫_BZ d²k (Cartesian k), not the BZ average.
    # Divide by the BZ area |det B| = (2π)²/A_cell to get per-site quantities.
    # (The DOS setup uses A = 2π·I, so there B = I and |det B| = 1 by accident.)
    vol = abs(det(bz.B))
    return hv, bz, vol
end

# ---------------------------------------------------------------------------
# closed forms (per site, ∫ g dE = 1)
# ---------------------------------------------------------------------------
g_square(E, t) = abs(E) < 4t ? ellipk(1 - (E / 4t)^2) / (2π^2 * t) : 0.0

function g_triangular(E, t)
    (-6t < E < 3t) || return 0.0
    r = sqrt(3 - E / t)
    m = (3 - r) * (1 + r)^3 / (16r)
    return r > 1 ? ellipk(m) / (2π^2 * t * sqrt(r)) :
                   2ellipk(1 / m) / (π^2 * t * sqrt((3 - r) * (1 + r)^3))
end

# your formula from dos_test.jl: t' on one bond direction, t on the other two (in-band only)
function g_anisotropic(ω, t, tp)
    s = sqrt(t^2 + 2tp^2 - tp * ω)
    κ² = 16t * s * tp^2 / ((t + s)^2 * (4tp^2 - (t - s)^2))
    f = 1 / (2π^2 * sqrt(t * s))
    return κ² > 1 ? f * ellipk(1 / κ²) : κ² < 1 ? f * sqrt(κ²) * ellipk(κ²) : Inf
end

band_bottom(t, tp) = -4t - 2tp
band_top(t, tp) = tp < t / 2 ? 4t - 2tp : 2tp + t^2 / tp
# DOS step at the band bottom (all hoppings > 0): 1 / (4π √det M), det M = t1t2 + t2t3 + t3t1
step_bottom(t1, t2, t3) = 1 / (4π * sqrt(t1 * t2 + t2 * t3 + t3 * t1))

# ---------------------------------------------------------------------------
@testset "triangular lattice" begin

@testset "Fourier series reproduces ε(k)" begin
    t1, t2, t3 = 0.3, 1.0, 0.7          # all different, so a swapped index shows up
    H = triangular_series(t1, t2, t3)
    pts = [(0.0, 0.0), (π, π), (π, 0.0), (0.0, π), (4π / 3, 2π / 3), (0.37, -1.91), (2.5, 5.1)]
    for (k1, k2) in pts
        @test real(H(SVector(k1, k2))) ≈ ε_exact(k1, k2, t1, t2, t3) atol = 1e-12
    end
end

@testset "closed forms are mutually consistent (no AutoBZ)" begin
    for E in (-5.5, -3.0, 0.0, 1.5, 2.5, 2.9)
        @test g_anisotropic(E, 1.0, 1.0) ≈ g_triangular(E, 1.0) rtol = 1e-8
    end
    @test g_triangular(-6 + 1e-10, 1.0) ≈ step_bottom(1, 1, 1) rtol = 1e-4
    @test g_square(-4 + 1e-10, 1.0) ≈ step_bottom(1, 1, 0) rtol = 1e-4
    @test g_anisotropic(band_bottom(1, 0.4) + 1e-9, 1.0, 0.4) ≈ step_bottom(1, 1, 0.4) rtol = 1e-3
    # integrate the closed form for t' = t: should be 1
    Es = range(-6 + 1e-6, 3 - 1e-6, length=200_001)
    @test sum(g_triangular.(Es, 1.0)) * step(Es) ≈ 1 rtol = 2e-3
end

@testset "DOS normalisation (PTR, η = 0.05)" begin
    g = dos_function(1.0, 1.0, 0.4; η=0.05, alg=PTR(npt=200))
    dE = 0.02
    Es = -12:dE:10
    total = sum(g, Es) * dE
    @info "∫ g dE from AutoBZ (expect ≈ 1 per site; ≈ 39.5 means no 1/(2π)² factor)" total
    @test total ≈ 1 atol = 0.02          # Lorentzian tails outside the window lose < 1%
end

@testset "DOS vs closed forms (IAI, η = 1e-4)" begin
    @testset "square lattice (t3 = 0)" begin
        g = dos_function(1.0, 1.0, 0.0)
        for E in (-3.5, -2.0, -0.7, 0.5, 1.5, 3.0)
            @test g(E) ≈ g_square(E, 1.0) rtol = 2e-3
        end
    end
    @testset "isotropic triangular (t1 = t2 = t3)" begin
        g = dos_function(1.0, 1.0, 1.0)
        for E in (-5.5, -3.0, 0.0, 1.5, 2.5, 2.9)
            @test g(E) ≈ g_triangular(E, 1.0) rtol = 2e-3
        end
    end
    @testset "anisotropic, t' = $tp on σ1 (your geometry)" for tp in (0.4, 0.75)
        g = dos_function(tp, 1.0, 1.0)
        Es = tp == 0.4 ? (-4.5, -3.0, -1.0, 0.3, 1.2, 2.6) : (-4.0, -2.0, 0.0, 1.0, 2.4)
        for E in Es
            @test g(E) ≈ g_anisotropic(E, 1.0, tp) rtol = 2e-3
        end
    end
    @testset "DOS does not depend on which bond carries t'" begin
        gσ1 = dos_function(0.4, 1.0, 1.0)
        gσ3 = dos_function(1.0, 1.0, 0.4)
        for E in (-4.0, -1.0, 0.3, 2.0)
            @test gσ1(E) ≈ gσ3(E) rtol = 1e-3
        end
    end
end

@testset "band edges, step and van Hove peak (t' = 0.4)" begin
    t, tp = 1.0, 0.4
    g = dos_function(tp, t, t)
    Eb, Et = band_bottom(t, tp), band_top(t, tp)          # -4.8, 3.2
    @test g(Eb - 0.5) < 1e-3
    @test g(Et + 0.5) < 1e-3
    @test g(Eb + 0.01) ≈ step_bottom(t, t, tp) rtol = 1e-2
    # log singularity from the saddles at E = 2t'
    @test g(2tp + 0.002) > 2 * max(g(2tp - 0.5), g(2tp + 0.5))
end

@testset "transport function (t' = 0.4 on σ3, Cartesian velocities)" begin
    t, tp = 1.0, 0.4
    hv, bz, vol = velocity_setup(t, t, tp)
    @test vol ≈ (2π)^2 / (S3 / 2) rtol = 1e-12

    @testset "sum rule ∫ Φ_αβ dε = ⟨v_α v_β⟩ (β = 2, any β works)" begin
        # exact: ⟨vx²⟩ = 2.5t² + 0.5t'², ⟨vy²⟩ = 1.5(t² + t'²), ⟨vx vy⟩ = (√3/2)(t² − t'²)
        expected = SMatrix{2,2}(2.5t^2 + 0.5tp^2, (S3 / 2) * (t^2 - tp^2),
                                (S3 / 2) * (t^2 - tp^2), 1.5 * (t^2 + tp^2))
        β = 2.0
        solver = TransportFunctionSolver(hv, bz, PTR(npt=100); β, μ=0.0)
        D(μ) = (AutoBZ.update_tf!(solver; β, μ); solve!(solver).value)
        dμ = 0.05
        Φsum = -real.(sum(D, -12:dμ:10)) * dμ / vol    # D uses f' < 0, so Φ = -D
        @info "∫Φ dε: AutoBZ vs exact" Φsum expected ratio = Φsum[1, 1] / expected[1, 1]
        @test Φsum[1, 1] ≈ expected[1, 1] rtol = 1e-3
        @test Φsum[2, 2] ≈ expected[2, 2] rtol = 1e-3
        @test Φsum[1, 2] ≈ expected[1, 2] rtol = 1e-3
    end

    Es    = (-4.0, -2.0, 0.0, 1.5, 2.5)
    Φx_ref = (0.1230, 0.3765, 0.5066, 0.3995, 0.2088)    # triangle method
    Φy_ref = (0.0950, 0.2825, 0.3548, 0.2176, 0.0978)

    @testset "point values, low-T TransportFunctionSolver (β = 50)" begin
        β = 50.0
        solver = TransportFunctionSolver(hv, bz, PTR(npt=1200); β, μ=0.0)
        Φ(ε) = (AutoBZ.update_tf!(solver; β, μ=ε); -real.(solve!(solver).value) / vol)
        for (E, rx, ry) in zip(Es, Φx_ref, Φy_ref)
            val = Φ(E)
            @test val[1, 1] ≈ rx rtol = 1e-2
            @test val[2, 2] ≈ ry rtol = 1e-2
        end
    end

    @testset "point values, TransportDistributionSolver (η = 0.01)" begin
        η = 0.01
        td = TransportDistributionSolver(EtaSelfEnergy(η), hv, bz, PTR(npt=2000);
                                         ω₁=0.0, ω₂=0.0, μ=0.0)
        Φη(ε) = (AutoBZ.update_td!(td; ω₁=0.0, ω₂=0.0, μ=ε); 2π * η * real.(solve!(td).value) / vol)
        for (E, rx, ry) in zip(Es, Φx_ref, Φy_ref)
            val = Φη(E)
            @test val[1, 1] ≈ rx rtol = 5e-2      # Lorentzian tails smear Φ by O(η)
            @test val[2, 2] ≈ ry rtol = 5e-2
        end
    end
end

end
