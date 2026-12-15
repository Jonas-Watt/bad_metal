# Checks that the Julia closed forms (triangular_analytic.jl, taken from dos_test.jl)
# agree with the MATLAB ones (triangular_dos.m, triangular_transport.m).
#
# 1. in MATLAB:  run('checks/matlab_reference.m')       -> checks/matlab_reference.csv
# 2. in Julia:   julia --project=. checks/compare_julia_matlab.jl

using Test
include(joinpath(@__DIR__, "..", "src", "triangular_analytic.jl"))

ref = joinpath(@__DIR__, "matlab_reference.csv")
isfile(ref) || error("$ref not found; run checks/matlab_reference.m in MATLAB first")
rows = [parse.(Float64, split(l, ',')) for l in readlines(ref)[2:end]]

maxdev = zeros(4)
@testset "Julia vs MATLAB closed forms ($(length(rows)) energies)" begin
    for (t, tp, ω, rho, Pxx, Pyy) in rows
        pp, qq = Φ_pp_qq(ω, t, tp)
        vals = (dos_ana(ω, t, tp), pp/4, 3qq/4, (pp + qq)/4)
        refs = (rho, Pxx, Pyy, Pxx + Pyy/3)   # last: dos_test.jl's Φ_xx_ana in Cartesian terms
        for i in 1:4
            @test vals[i] ≈ refs[i] rtol = 1e-8 atol = 1e-12
            maxdev[i] = max(maxdev[i], abs(vals[i] - refs[i])/max(abs(refs[i]), 1e-12))
        end
    end
end
println("max relative deviation: DOS ", maxdev[1], ", Φ_xx ", maxdev[2], ", Φ_yy ", maxdev[3],
        ", Φ_xx_ana (dos_test.jl) ", maxdev[4])
