module Symbols

using Makie
using LinearAlgebra

using MMJMesh
using MMJMesh.MMJBase

export PSymbol, SymbolCollection, addsymbol!, drawsymbols!


# -------------------------------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------------------------------

"""
    _bestindex(ads, sds)

Given actual direction vectors `ads` and symbol direction vectors `sds`,
computes the index `i` such that `ads[i]` is the best orientation for the
symbol.
"""
function _bestindex(ads::RealVecVec, sds::RealVecVec)
    badness(a, b) = -a ⋅ b / (norm(a) * norm(b))
    bs = [sum([badness(sd, ad) for ad = ads]) for sd = sds]
    return findmin(bs)[2]
end


"""
    PSymbol(marker, directions, angles, style=Dict())

Plot symbol drawn with `marker` rotated by one of the `angles`, the one whose entry in
`directions` fits the actual directions best. The `style` holds attributes for `scatter!`.
"""
struct PSymbol
    marker
    directions::RealVecVec
    angles::RealVec
    style::Dict{Symbol,Any}
end

PSymbol(marker, directions, angles) = PSymbol(marker, directions, angles, Dict{Symbol,Any}())


# -------------------------------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------------------------------


struct PlacementList
    points::RealVecVec
    angles::RealVec
    PlacementList() = new(Vector{Vector{Float32}}(undef, 0), Float32[])
end


const SymbolCollection = Dict{PSymbol,PlacementList}


function addsymbol!(sps::SymbolCollection, s::PSymbol, position::RealVec, directions::RealVecVec)
    !haskey(sps, s) && (sps[s] = PlacementList())
    sp = sps[s]
    push!(sp.points, position)
    push!(sp.angles, s.angles[_bestindex(directions, s.directions)])
end


function drawsymbols!(ax, sps::SymbolCollection)
    for (symbol, placements) = sps
        if !isempty(placements.points)
            Makie.scatter!(
                ax,
                placements.points |> tomatrix;
                marker=symbol.marker,
                rotation=placements.angles, symbol.style...
            )
        end
    end
end

end