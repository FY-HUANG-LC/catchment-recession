# Catchment recession: storage observations and predictability

This repository is being prepared to accompany the manuscript *Conservation-induced degeneracy of storage observations and conditional predictability of catchment recession*.

The study asks why two subsurface states with the same streamflow and total excess storage can have different recessions, and which additional measurements help distinguish them. It combines a spectral model of saturated–unsaturated drainage, bounded-recharge optimisation, independent OpenFOAM simulations, and exploratory tests using the Weierbach and Panola catchment records.

## Release status

This repository currently contains only this README. The manuscript, code, data, and simulation outputs have not been deposited here. There is no archived release or repository DOI yet.

## Planned materials

- **Spectral model and prediction bounds:** scripts and configurations for the drainage model, observation kernels, and conditional forecast spans.
- **Numerical checks:** representative OpenFOAM Foundation 7 cases and reference outputs for the linear and nonlinear comparisons.
- **Figures and tables:** source inputs and scripts for regenerating the figures and tables.
- **Field analysis:** scripts and, where redistribution is permitted, the processed event inputs used for the retrospective prediction tests. The field tests are exploratory and do not validate the theoretical scaling laws.

The release notes will distinguish scripts that rerun simulations from scripts that regenerate figures using archived outputs. They will also identify the software versions, commands, and expected outputs needed to check the results.

## Field data sources

- [Weierbach Experimental Catchment hydrological and isotopic database](https://doi.org/10.5281/zenodo.4537700)
- [Panola precipitation, air temperature, streamflow, and well water levels, 2001–2003](https://doi.org/10.5066/P96549L0)
- [Panola wet deposition and streamwater solute fluxes, water years 1986–2016](https://doi.org/10.5066/P94JC2PD)
- [Panola daily mean runoff and precipitation, water years 1986–2019](https://doi.org/10.5066/P1D2F2H8)

These links identify the original data releases. No raw observations from those archives are included here.

## Licence and citation

Licensing and the release citation will be added once the deposit has been finalised. The source data remain subject to their respective providers’ terms.
