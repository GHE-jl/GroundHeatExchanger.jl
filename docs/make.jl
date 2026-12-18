using GroundHeatExchanger
using GroundResponse, GroundHeatExchangerANN
# Loads the package extension GroundHeatExchangerTRCMExt, so that the docstring of the TRCM method of
# `outlet_gfunction` is rendered.
using GroundHeatExchangerTRCM
using Documenter

const TRCMExt = Base.get_extension(GroundHeatExchanger, :GroundHeatExchangerTRCMExt)

# Make `using GroundHeatExchanger` available to every doctest in docstrings and pages.
DocMeta.setdocmeta!(
    GroundHeatExchanger,
    :DocTestSetup,
    :(using GroundHeatExchanger);
    recursive = true,
)

makedocs(;
    # The upstream modules are listed so that the docstrings of the re-exported symbols cited in
    # these pages can be repeated (api.md); their own exports are checked in their own sites.
    modules = [GroundHeatExchanger, TRCMExt, GroundResponse, GroundHeatExchangerANN],
    checkdocs_ignored_modules = [GroundResponse, GroundHeatExchangerANN],
    # Source links of those docstrings, at the release tag of the installed version
    remotes = Dict(
        pkgdir(m) => (Remotes.GitHub("GHE-jl", "$(nameof(m)).jl"), "v$(pkgversion(m))")
        for m in (GroundResponse, GroundHeatExchangerANN)
    ),
    authors = "Gabriel-Dion <dion.gabriel100@gmail.com>",
    sitename = "GroundHeatExchanger.jl",
    format = Documenter.HTML(;
        canonical = "https://GHE-jl.github.io/GroundHeatExchanger.jl",
        edit_link = "main",
        assets = String[],
        mathengine = Documenter.KaTeX(),
        sidebar_sitename = false,
    ),
    pages = [
        "Home" => "index.md",
        "Tutorial" => "tutorial.md",
        "Modeling theory" => [
            "Simulation pipeline" => "theory/overview.md",
            "Spatial superposition" => "theory/spatial.md",
            "Temporal superposition" => "theory/superposition.md",
            "Fluid temperature" => "theory/temperature.md",
            "g-function interpolation" => "theory/interpolation.md",
        ],
        "Utilities" => "utilities.md",
        "API reference" => "api.md",
        "References" => "references.md",
    ],
    # checkdocs only covers symbols defined in GroundHeatExchanger itself; re-exported symbols from
    # BoreholeResistance.jl, GroundResponse.jl and GroundHeatExchangerANN.jl are documented in their
    # own package sites.
    checkdocs = :exports,
)

deploydocs(;
    repo = "github.com/GHE-jl/GroundHeatExchanger.jl",
    devbranch = "main",
    versions = nothing,
)
