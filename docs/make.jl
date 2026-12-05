# Build the documentation:
#
#   julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
#   julia --project=docs docs/make.jl
#
# The pages are in docs/src and the site is written to docs/build (open
# docs/build/index.html). Every code block marked `@example` runs during the
# build, so the outputs and figures on the pages are those of the current code.

using Documenter
using Konda
# The packages behind the extensions, so that the methods and docstrings they
# add (lattice maps, Makie and PlotlyBase figures) are part of the reference.
# `import` keeps their exported names (TrackPad's `orbit`, PlotlyBase's `Plot`)
# from clashing with Konda's and Makie's.
using CairoMakie
import PlotlyBase
import TrackPad

const EXTENSIONS = [Base.get_extension(Konda, name)
                    for name in (:KondaMakieExt, :KondaPlotlyBaseExt, :KondaTrackPadExt)]
any(isnothing, EXTENSIONS) && error("a Konda extension did not load")

makedocs(;
    sitename="Konda.jl",
    authors="Yue Hao",
    modules=[Konda; EXTENSIONS],
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        edit_link="main",
        size_threshold_warn=300 * 2^10,
        size_threshold=600 * 2^10,
    ),
    pages=[
        "Home" => "index.md",
        "Tutorial: the Hénon map" => "tutorial.md",
        "The method" => "theory.md",
        "Guide" => [
            "Maps and observables" => "guide/maps.md",
            "Koopman eigenfunctions" => "guide/koopman.md",
            "Subspaces, Jordan chains and invariants" => "guide/subspaces.md",
            "Normal forms and resonances" => "guide/normalform.md",
            "Invariant flows" => "guide/flows.md",
            "Invariant tori" => "guide/tori.md",
            "Tracking, NAFF and EDMD" => "guide/tracking.md",
            "Lattices with TrackPad" => "guide/lattices.md",
            "Plotting" => "guide/plotting.md",
        ],
        "Conventions and limitations" => "conventions.md",
        "How the code is organised" => "internals.md",
        "API reference" => "api.md",
    ],
    checkdocs=:exports,       # every exported name with a docstring must be on a page
)

# Publishes docs/build to the gh-pages branch when run by GitHub Actions; does
# nothing on a local machine.
deploydocs(; repo="github.com/MSU-Beam-Dynamics/Konda.jl.git", devbranch="main",
           push_preview=true)
