# Checks whether SymbolicUtils' `simplify_div` cancels the numeric content of a
# rational expression with integer coefficients > typemax(Int).
# See https://github.com/JuliaSymbolics/SymbolicUtils.jl/issues/1111
#
# Once this passes, delete `MMJBase.cancel` and the SymbolicUtils compat pin.
#
# Runs in a temporary environment with the latest releases, independent of the
# package environment and its compat bounds:
#
#     julia test/upstream/simplifydiv.jl

using Pkg
Pkg.activate(temp=true)
Pkg.add(["Symbolics", "SymbolicUtils"])
Pkg.status()

using Symbolics, Test

@variables a b x

# Example from the issue
p = big(10)^19
q = big(10)^18
sp = simplify((p * x + p) / (p * x))
sq = simplify((q * x + q) / (q * x))
@show sp sq

huge = (
    Num(202925802399989760000000) * a^4 +
    Num(131121287704608768000000) * a^2 * b^2 +
    Num(202925802399989760000000) * b^4
) / (Num(45528224897433600000000) * a^3 * b^3)

s = simplify(huge)
@show s

@testset "simplify_div cancels numeric content" begin
    @test isequal(numerator(sp), 1 + x) && isequal(denominator(sp), x)
    @test isequal(numerator(sq), 1 + x) && isequal(denominator(sq), x)
    @test isequal(numerator(s), Num(780) * a^4 + Num(504) * a^2 * b^2 + Num(780) * b^4)
    @test isequal(denominator(s), Num(175) * a^3 * b^3)
end
