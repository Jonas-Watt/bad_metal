using OffsetArrays
using LinearAlgebra
using Plots
using LaTeXStrings
using Elliptic
using StaticArrays
using AutoBZ
include(joinpath(@__DIR__, "checks", "triangular_analytic.jl")) # dos_ana, Φ_pp_qq (checked against MATLAB)

function test_dos_trans()
    t = 1.0 # hopping amplitude
    tprime = 0.8t # hopping amplitude
    #=
    construct the array of 1x1 SMatrix coefficients and use an OffsetArray so that the
    array indices correspond to the R integer multi-index of the Fourier series
    =#
    C = OffsetArray(zeros(SMatrix{1,1,Float64,1}, 3, 3), -1:1, -1:1)
    C[1, 0] = C[-1, 0] = @SMatrix [-tprime]
    C[0, 1] = C[0, -1] = -@SMatrix [t]
    C[-1, 1] = C[1, -1] = -@SMatrix [t]
    #H = FourierSeries(C, period=2pi)
    H = HamiltonianInterp(AutoBZ.Freq2RadSeries(FourierSeries(C, period=2pi)))

    ω = 10
    ħ = 1.0 # reduced Planck's constant
    η = 1e-4 # broadening
    Σ = EtaSelfEnergy(η)
    #bz = load_bz(FBZ(2), Diagonal(collect(AutoBZ.period(H))))
    #solver = DOSSolver(Σ, HamiltonianInterp(AutoBZ.Freq2RadSeries(H)), bz, IAI(); ω);
    bz = load_bz(FBZ(2),SMatrix{2,2}([1.0 0.5; 0.0 sqrt(3)/2]))
    solver = DOSSolver(Σ, H, bz, IAI(); ω)
    dos(ω) = (AutoBZ.update_dos!(solver; ω); solve!(solver).value/abs(det(bz.B)))

    freqs = range(-ω, ω, length=200)
    plot(freqs, dos.(freqs),
        title=L"anisotropic triangular lattice at $t'=%$tprime t$",
        xguide="ω", yguide="DOS", label="numeric, η=$η")

    band_bottom(t, tprime) = -4t-2tprime
    band_top(t, tprime) =
        if tprime<t/2
            4t-2tprime
        else
            2tprime+t^2/tprime
        end
    freqs_ana = freqs[band_bottom(t,tprime) .< freqs .< band_top(t,tprime)]
    p1 = plot!(freqs_ana, dos_ana.(freqs_ana, t, tprime), label="analytic")

    p2 = plot(freqs_ana, dos_ana.(freqs_ana, t, tprime) - dos.(freqs_ana), label="deviation")

    plot(p1, p2, layout=(2,1), link = :x)
    savefig("dos_η$η.pdf")

    # Transport function
    β = 40.0
    for kernel in [:fermi, :lorentzian]
        hv = GradientVelocityInterp(H, bz.A; gauge=Hamiltonian())
        solver = TransportFunctionSolver(hv, bz, IAI(); β, μ=0.0)
        Φ_xx(ω) = (AutoBZ.update_tf!(solver; β, μ=ω); -real.(solve!(solver).value[1,1]) / abs(det(bz.B)))
        plot(freqs, Φ_xx.(freqs), label="numeric temp., β=$β, $kernel broadening")

        Φ_xx_ana(ω) = sum(Φ_pp_qq(ω, t, tprime))/4  # (Φ_pp + Φ_qq)/4

        p1 = plot!(freqs_ana, Φ_xx_ana.(freqs_ana), label="analytic")

        p2 = plot(freqs_ana, Φ_xx_ana.(freqs_ana) - real.(Φ_xx.(freqs_ana)), label="deviation")

        plot(p1, p2, layout=(2,1), link = :x)
        savefig("transport_$(kernel)_β$β.pdf")
    end
end
