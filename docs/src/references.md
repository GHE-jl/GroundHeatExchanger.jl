# References

The methods implemented in this package are drawn from the following sources.

## Convolution methods

- **Marcotte, D., & Pasquier, P.** (2008). Fast fluid and ground temperature computation for
  geothermal ground-loop heat exchanger systems. *Geothermics*, 37(6), 651–665.
  <https://doi.org/10.1016/j.geothermics.2008.08.003>
  The FFT-based convolution behind [`convolution`](@ref).

- **Pasquier, P., & Marcotte, D.** (2013). Efficient computation of heat flux signals to ensure the
  reproduction of prescribed temperatures at several interacting heat sources. *Applied Thermal
  Engineering*, 59(1–2), 515–526. <https://doi.org/10.1016/j.applthermaleng.2013.06.018>

- **Beaudry, G., Pasquier, P., & Nguyen, A.** (2024). New formulations and experimental validation of
  non-stationary convolutions for the fast simulation of time-variant flowrates in ground heat
  exchangers. *Science and Technology for the Built Environment*, 30(3), 208–219.
  <https://doi.org/10.1080/23744731.2023.2279468>
  The non-stationary convolution behind [`convolution_ns`](@ref).

## Borefield spatial superposition

- **Guo, Y., Hu, X., Banks, J., & Liu, W. V.** (2021). Considering buried depth for vertical
  borehole heat exchangers in a borehole field with groundwater flow — An extended solution.
  *Energy and Buildings*, 235, 110722. <https://doi.org/10.1016/j.enbuild.2021.110722>
  The uniform-flux superposition (M1) of [`bc_I`](@ref).

- **Cimmino, M., & Bernier, M.** (2014). A semi-analytical method to generate g-functions for
  geothermal bore fields. *International Journal of Heat and Mass Transfer*, 70, 641–650.
  <https://doi.org/10.1016/j.ijheatmasstransfer.2013.11.037>
  The boundary conditions, the segment discretisation of [`bc_III`](@ref) and the time-marching
  solution of [`bc_II`](@ref) / [`bc_III`](@ref).

- **Cimmino, M.** (2015). The effects of borehole thermal resistances and fluid flow rate on the
  g-functions of geothermal bore fields. *International Journal of Heat and Mass Transfer*, 91,
  1119–1127. <https://doi.org/10.1016/j.ijheatmasstransfer.2015.08.041>
  The BC-IV boundary condition of [`bc_IV`](@ref) and its steady U-tube model.

- **Cimmino, M.** (2019). Semi-analytical method for g-function calculation of bore fields with
  series- and parallel-connected boreholes. *Science and Technology for the Built Environment*,
  25(8), 1007–1022. <https://doi.org/10.1080/23744731.2019.1622937>
  The coupling of the boreholes through the fluid behind [`bc_IV`](@ref).

- **Cimmino, M., & Cook, J. C.** (2022). pygfunction 2.2: New features and improvements in accuracy
  and computational efficiency. *Research Conference Proceedings, IGSHPA Research Track 2022*,
  45–52. <https://doi.org/10.22488/okstate.22.000015>
  The "mixed inlet fluid temperatures" (MIFT) boundary condition and the effective borehole wall
  temperature returned by [`bc_IV`](@ref).

- **Hellström, G.** (1991). *Ground heat storage: Thermal analyses of duct storage systems*
  (Doctoral thesis). University of Lund.
  The steady-state U-tube (Δ-circuit) model of [`bc_IV`](@ref).

- **Cimmino, M., Bernier, M., & Adams, F.** (2013). A contribution towards the determination of
  g-functions using the finite line source. *Applied Thermal Engineering*, 51(1–2), 401–412.
  <https://doi.org/10.1016/j.applthermaleng.2012.07.044>
  The geometric hour → decade sub-sampling of the time axis used by `interp = true`.

- **Dusseault, B., Pasquier, P., & Marcotte, D.** (2018). A block matrix formulation for efficient
  g-function construction. *Renewable Energy*, 121, 249–260.
  <https://doi.org/10.1016/j.renene.2017.12.092>
  The block-matrix system that the marching solver solves by forward substitution, and the method
  behind `bloc_matrix_legacy` and `segment_response_legacy`.

- **Nguyen, A., & Pasquier, P.** (2021). A successive flux estimation method for rapid g-function
  construction of small to large-scale ground heat exchanger. *Renewable Energy*, 165, 359–368.
  <https://doi.org/10.1016/j.renene.2020.10.074>
  The successive-flux method behind `successive_flux_legacy`, and the sub-sampling of the time
  axis.

- **Cimmino, M.** (2018). Fast calculation of the g-functions of geothermal borehole fields using
  similarities in the evaluation of the finite line source solution. *Journal of Building
  Performance Simulation*, 11(6), 655–668. <https://doi.org/10.1080/19401493.2017.1423390>
  The time-marching BC-III solver behind `segment_response_marching_legacy`.

## Fluid temperature and outlet g-function

- **Claesson, J., & Javed, S.** (2011). An analytical method to calculate borehole fluid temperatures
  for time-scales from minutes to decades. *ASHRAE Transactions*, 117(PART 2), 279–288.
  The mean-fluid-temperature framework underlying [`fluid_temperature`](@ref).

- **Pasquier, P., Zarrella, A., & Labib, R.** (2018). Application of artificial neural networks to
  near-instant construction of short-term g-functions. *Applied Thermal Engineering*, 143, 910–921.
  <https://doi.org/10.1016/j.applthermaleng.2018.07.137>
  The [`PublishedANN`](@ref) model of `GroundHeatExchangerANN.jl`, and its join to a long-term
  model in [`outlet_gfunction`](@ref).

- **Pasquier, P., & Marcotte, D.** (2020). Robust identification of volumetric heat capacity and
  analysis of thermal response tests by Bayesian inference with correlated residuals. *Applied
  Energy*, 261, 114394. <https://doi.org/10.1016/j.apenergy.2019.114394>
  The [`DeepANN`](@ref) model of `GroundHeatExchangerANN.jl` (wider validity ranges, the default
  of [`outlet_gfunction`](@ref)).

- **Pasquier, P., & Marcotte, D.** (2014). Joint use of quasi-3D response model and spectral method
  to simulate borehole heat exchanger. *Geothermics*, 51, 281–299.
  <https://doi.org/10.1016/j.geothermics.2014.02.001>
  The thermal resistance and capacity model, the short-term model of the TRCM method of
  [`outlet_gfunction`](@ref).

- **Rose, C., Pasquier, P., Nguyen, A., & Labib, R.** (2026). A unified framework for the
  construction of short- and long-term g-functions for parallel-connected ground heat exchangers.
  *International Journal of Heat and Mass Transfer*, 261, 128565.
  <https://doi.org/10.1016/j.ijheatmasstransfer.2026.128565>
  The combination of the TRCM borehole-to-borehole responses on the outlet (`long = :trcm`) of
  [`outlet_gfunction`](@ref).

## Load profile and resistance

- **Bernier, M. A., Pinel, P., Labib, R., & Paillot, R.** (2004). A Multiple Load Aggregation
  Algorithm for Annual Hourly Simulations of GCHP Systems. *HVAC&R Research*, 10(4), 471–487.
  <https://doi.org/10.1080/10789669.2004.10391115>
  The synthetic annual load profile generated by [`ground_load_profile`](@ref).

- **Javed, S., & Spitler, J.** (2017). Accuracy of borehole thermal resistance calculation methods
  for grouted single U-tube ground heat exchangers. *Applied Energy*, 187, 790–806.
  The effective borehole resistance ``R_b^*`` consumed from `BoreholeResistance.jl`.

## Validation

- **Lamarche, L.** (2023). Fundamentals of Geothermal Heat Pump Systems: Design and Application.
  Springer Nature Switzerland. https://books.google.ca/books?id=3erMzwEACAAJ. The validations in `validation_Lamarche2023.jl`.
