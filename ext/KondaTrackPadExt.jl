module KondaTrackPadExt

using Konda
using TrackPad
using StaticArrays

"""
    TaylorMap(lat::TrackPad.Lattice, beam::TrackPad.Beam; order=3, dp=0.0, wrt=:deltap)

The 4-D transverse one-turn Taylor map `(x, px, y, py)` of a periodic TrackPad
lattice at the fixed momentum offset `dp`, expanded to `order` about the 4-D
closed orbit and stored in deviations from it, ready for
[`koopman_analysis`](@ref) and [`normal_form`](@ref).

The lattice is expanded with `TrackPad.tpsa_map` (radiation off); the
longitudinal position is dropped and the momentum offset is a fixed parameter,
so the lattice should have no active RF cavity. `dp` is the relative momentum
offset `(P - P₀)/P₀`, or TrackPad's stored energy coordinate with `wrt=:deltae`.

Returns the map; the closed orbit used is `Konda.closed_orbit(lat, beam; dp)`.
"""
function Konda.TaylorMap(lat::TrackPad.Lattice, beam::TrackPad.Beam;
                         order::Integer=3, dp::Real=0.0, wrt::Symbol=:deltap)
    co = Konda.closed_orbit(lat, beam; dp=dp, wrt=wrt)
    polys = TrackPad.tpsa_map(lat, beam; order=Int(order), closed_orbit=co)
    m6 = Konda.TaylorMap(collect(polys))
    m4 = Konda.restrict(m6, 1:4)
    m4.c[:, 1] .-= co[1:4]
    return m4
end

"""
    Konda.closed_orbit(lat, beam; dp=0.0, wrt=:deltap) -> Vector{Float64}

The 6-D point `(x, px, y, py, 0, δE)` of the 4-D closed orbit of a TrackPad
lattice at momentum offset `dp`: the expansion point of the lattice
[`TaylorMap`](@ref). Phase-space points passed to the Koopman analysis are
deviations from its first four coordinates.
"""
function Konda.closed_orbit(lat::TrackPad.Lattice, beam::TrackPad.Beam;
                            dp::Real=0.0, wrt::Symbol=:deltap)
    co4 = TrackPad.find_closed_orbit_4d(lat, beam; dp=Float64(dp), wrt=wrt)
    δE = wrt === :deltae ? Float64(dp) : TrackPad.deltae_from_deltap(Float64(dp), beam.beta)
    return [co4[1], co4[2], co4[3], co4[4], 0.0, δE]
end

"""
    Konda.transverse_map(lat, beam; dp=0.0, wrt=:deltap) -> Function

The exact (tracked, not truncated) one-turn map of a TrackPad lattice acting on
4-D deviations `(x, px, y, py)` from the closed orbit at momentum offset `dp`:
the map whose Taylor expansion is `TaylorMap(lat, beam; dp)`. Use it with
[`orbit`](@ref) to compare the Koopman analysis against tracking. A lost
particle yields `NaN`s.
"""
function Konda.transverse_map(lat::TrackPad.Lattice, beam::TrackPad.Beam;
                              dp::Real=0.0, wrt::Symbol=:deltap)
    co = Konda.closed_orbit(lat, beam; dp=dp, wrt=wrt)
    return function (x)
        r = TrackPad.track(lat, SVector{6,Float64}(x[1] + co[1], x[2] + co[2], x[3] + co[3],
                                                   x[4] + co[4], co[5], co[6]), beam)
        return [r[1] - co[1], r[2] - co[2], r[3] - co[3], r[4] - co[4]]
    end
end

end # module
