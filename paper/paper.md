---
title: 'GHE.jl: an open and validated Julia ecosystem for the simulation and design of ground heat exchangers'
tags:
  - Julia
  - geothermal energy
  - ground heat exchanger
  - ground source heat pump
  - g-function
  - thermal response test
authors:
  - name: Gabriel Dion
    orcid: 0000-0000-0000-0000
    affiliation: 1
affiliations:
  - name: Polytechnique Montréal, Montréal, Québec, Canada
    index: 1
date: 15 December 2026
bibliography: paper.bib
---

<!-- TODO before submission: ORCID, full affiliation (department), co-authors if any,
     and the funding in the Acknowledgements. HTML comments are not rendered by JOSS. -->

# Summary

Ground source heat pump (GSHP) systems exchange heat with the ground through boreholes, the ground
heat exchangers (GHE). Designing and operating them requires a chain of thermal models: the
thermal resistance between the fluid and the borehole wall, the response of the ground to a heat
load (the g-function), the superposition of a time-varying load over decades, the sizing of the
borehole length, and the interpretation of the field tests that measure the ground properties.
GHE.jl is an ecosystem of Julia [@bezanson2017julia] packages that covers this chain, from the
simplest analytical models to advanced transient models, with every model tested against the
values published by the paper it implements. The ecosystem is hosted under the GHE-jl GitHub
organization, registered in the Julia General registry, and documented on a common site
(<https://GHE-jl.github.io/GHE.jl-docs/>). `GroundHeatExchanger.jl`, the assembly package that
holds this paper, re-exports the core packages so that a user needs a single
`using GroundHeatExchanger`.

# Statement of need

Despite the growth of GSHP systems, few open tools exist for geothermal calculations. In
practice, most design calculations are done in spreadsheets that each engineering firm develops
and keeps for itself, or in commercial software whose implementation cannot be inspected. The
open tools that do exist are mostly centred on one problem, such as the g-function of a borehole
field or the sizing of a borefield, and rarely cover the rest of the design chain. Most
importantly, the implementations are seldom checked against reference values. An inter-model
comparison of twelve sizing tools on the same test cases gave borehole lengths from 39.1 m to
59.7 m for a single borehole, and from 93.0 m to 128.9 m for a 5 × 5 field
[@ahmadfard2019review]. Without reference values, such discrepancies cannot be traced to a model
assumption or to an implementation error, and each new method published in the literature must
be reimplemented from the paper by every group that wants to use it.

GHE.jl addresses these needs with three choices. First, it provides both simple and advanced
models under one interface: the infinite line source [@ingersoll1948theory] and the multipole
borehole thermal resistance [@javed2017accuracy] sit next to the finite and moving line sources
[@cimmino2014semi; @pasquier2022mils], the short-term artificial neural networks
[@pasquier2018ann; @pasquier2020robust] and the quasi-3D thermal resistance and capacity models
(TRCM) [@pasquier2012trcm; @pasquier2014quasi3d; @rose2026unified]. A user can thus start with a
hand-checkable model and move to an advanced one without changing tools. Second, every model is
tested against the tables and figures of its source paper, and each package's documentation lists
which reference backs which function. Third, the ecosystem covers the design chain end to end:
resistance, ground response, simulation, sizing, heat pump performance, and the interpretation
of thermal response tests (TRT). The target audience is researchers who develop and compare GHE
models, engineers who need a transparent and verified alternative to in-house spreadsheets, and
students who learn the design methods.

# State of the field

The reference open implementation of g-functions is pygfunction [@cimmino2018fast;
@cimmino2022pygfunction], which also computes borehole resistances and fluid temperatures.
GHEtool [@peere2022ghetool] and GHEDesigner [@ghedesigner] build borefield sizing and layout
optimization on top of it. In Julia, GSHPsDesigner [@gshpsdesigner] targets the design of GSHP
systems, BoreholeNetworksSimulator.jl [@boreholenetworkssimulator] simulates networks of
interconnected boreholes, and Fimbul.jl [@fimbul] solves the full 3D subsurface flow and heat
transport with a numerical mesh. Commercial tools such as EED, GLHEPRO and Ground Loop Design are
widely used in practice but are closed source.

These tools do not provide the short-term outlet models (neural networks and TRCM), the
non-stationary convolution for time-varying flow rates [@beaudry2024nonstationary], the sizing
on the borehole outlet g-function [@dion2025sizing], the standing column well model
[@nguyen2025scw; @jacques2025scw], nor the interpretation of thermal response tests by
first-order approximations [@pasquier2018trt], model inversion and deconvolution
[@dion2022deconvolution]. Contributing them to an existing Python package was an alternative. We
chose to build a separate ecosystem for two reasons: these methods are developed and validated in our
research group, which needs one consistent implementation that follows each new publication, and
the stochastic and inverse problems we study call the same models thousands of times, which
benefits from Julia's compiled performance without a second, compiled language.

# Software design

The ecosystem is split into single-responsibility packages, each with its own versioning, tests
and documentation:

- `BoreholeResistance.jl`: fluid properties, convective and conductive resistances, and the
  multipole borehole and effective borehole resistances, for single and double U-tubes and
  coaxial exchangers [@javed2017accuracy; @claesson2019explicit; @lamarche2021coaxial].
- `GroundResponse.jl`: the infinite line and cylindrical sources, the finite line source, and
  their moving variants for groundwater advection, with borefield layout generators.
- `GroundHeatExchangerANN.jl` and `GroundHeatExchangerTRCM.jl`: the short-term outlet g-function
  of a borehole, from neural networks or from the TRCM.
- `GroundHeatExchanger.jl`: the spatial superposition into the borefield g-function, the
  g-function interpolation, the stationary and non-stationary FFT convolutions
  [@marcotte2008fast; @beaudry2024nonstationary], and the mean, inlet and outlet fluid
  temperatures.
- `GroundHeatExchangerSizing.jl`: the alternative ASHRAE sizing equation
  [@ahmadfard2018modifications] and the outlet g-function sizing [@dion2025sizing].
- `GroundSourceHeatPumpDesign.jl`: heat pump performance from manufacturer data, building to
  ground load conversion, and the simulation of a GSHP system with staging, non-stationary flow
  and source-side mitigation.
- `ThermalResponseTest.jl` and `ThermalResponseDeconvolution.jl`: the interpretation of TRTs
  and of operating data, by first-order approximations, model inversion and deconvolution.
- `StandingColumnWell.jl`: the analytical model of standing column wells operated with bleed.

Three design decisions follow from the statement of need. First, the packages compose through
small public interfaces. `GroundResponse.jl` exposes an abstract ground model type: a new ground
model only needs one method to be used by the superposition and the simulation, without changes
to either package. The TRCM joins `GroundHeatExchanger.jl` through a package extension, so users
who only need the analytical models do not load it. Second, the models are closed-form or
semi-analytical rather than meshed, which trades geological generality for evaluations in
milliseconds, as needed by Monte Carlo analyses, sensitivity analyses and inversions. Third, the
code follows the equations of the source papers, in one language, so that a function can be read
next to its reference. The cost of this layout is a heavier release process, since a change in a
core package must be registered before the downstream packages, and the AGPL-3.0 license, chosen
so that improvements to the models remain open.

The tests check the implementations against published values: the resistances of
@javed2017accuracy, @claesson2019explicit and @lamarche2021coaxial, the TRCM responses of
@pasquier2014quasi3d, the test cases of @ahmadfard2019review for sizing, and the outlet
g-function sizing of @dion2025sizing. The ecosystem counts about 900 tests, and each package
provides scripts that reproduce the figures of its documentation.

# Research impact statement

The ecosystem implements methods published by our research group since 2012, and gives them a common, tested implementation: the neural networks and TRCM of the short-term
response [@pasquier2018ann; @pasquier2020robust; @pasquier2014quasi3d], the non-stationary
convolution [@beaudry2024nonstationary], the TRT interpretation [@pasquier2018trt], the
deconvolution of TRT data [@dion2022deconvolution], the outlet g-function sizing
[@dion2025sizing], the standing column well model [@nguyen2025scw; @jacques2025scw], and the
short- and long-term g-functions of parallel-connected exchangers [@rose2026unified]. Four of the
packages were used for the Monte Carlo sizing of a recent study on the uncertainty of GHE sizing
[@dion2027stochastic]. The packages are registered in the Julia General registry, have continuous
integration on every push, and share one documentation site with tutorials, theory pages and the
references of every function.

<!-- TODO: add any external use (other groups, industry partners, courses), and the DOI of
     the stochastic sizing article once it is published. -->

# AI usage disclosure

Generative AI (Claude Code, Anthropic) was used to refactor parts of the code, write and extend
tests, write documentation pages and READMEs, and draft this paper. The models and their
validation were designed by the author. All AI-generated code was reviewed by the author and
verified by the test suites, which compare the results with the published reference values, and
by the scripts that reproduce the published figures. The paper was reviewed and edited by the
author, and its references were checked against the publishers' records.

<!-- TODO: confirm and adjust the scope of AI use above. -->

# Acknowledgements

<!-- TODO: funding sources and grant numbers. -->

# References
