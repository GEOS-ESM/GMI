# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]
### Fixed
### Added
### Changed
### Removed
### Deprecated


## [1.7.0] - 2026-12-07

### Fixed

- Fixed explosive volcanic pointwise SO2 emissions (now at proper heights and mw scaling)

### Added

- Added agent-oriented architecture documentation (`AGENTS.md`, `docs/ARCHITECTURE.md`, `docs/decisions.md`, `GMI_GridComp/ARCHITECTURE.md`)


## [1.6.2] - 2026-08-31

### Fixed

- Fixed mechanism name in rc file for StratTrop_HFC_S_Pyro and Standard

### Added

- Added Standard_Pyro mechanism


## [1.6.1] - 2026-07-02

### Added

- Added diagnostics: SO2_MMR, SO2CMASS and CPU_MAP  (introduced with Benchmark H)

### Changed

- In StratTrop_HFC_S_Pyro: Modified HSTAR for 4 PYRO reactions (S. Das)
  The Pyro kcalc F90 was generated with KMG v1.2.0, and then the K-rate for ISOP+OH=RIO2 was hand-edited.
  NOTE: Revisit the Pyro mech when time allows, to bring fully in line with JPL19 database.

- In Standard mech: Updated Henry Law coeffs for SO2, H2SO4 and DMS -- aligned with KMG v1.2.1


## [1.6.0] - 2026-04-07

### Fixed

- In Standard Mech: Fixed indexing in stOX_loss_reactions
- In Standard Mech: Fixed OCS_JRATE index

### Added

- In Standard: Added HCN and CH3CN with emissions from biomass burning (diurnal) and fossil fuels  (J. Liu)
- In Standard: Added flux emissions for 4 VSL Cl species
- Added FLOOR_VALUE resource setting
- Added resource settings to warn or halt model if Br, HBr or BrONO2 exceed a given limit
- Added several EM_ emissions diagnostics

### Changed

- Changed the default FLOOR value to be 1e-20 instead of 1e-30 for better solver convergence.
- FLOOR value now applies to non-transported species as well as transported ones.
- In Standard: Revised reactions to ensure that RIPA and RIO1 are produced.
- In Standard: Revised the "O+O" reaction to match the 2D model.
- Extended "_GMITEND" diagnostics to include non-transported species


## [1.5.1] - 2025-12-17

### Added

- Added a flag for each major routine in Run1/Run2, to easily turn them off for debugging

### Changed

- Now use setkins from KMG v1.1.0; zero-diff for Standard, Pyro; small updates for HFC_S, Minimal, JPL19


## [1.5.0] - 2025-10-31

### Fixed

- Fixed a memory leak in GmiSAD
- Fixed the diagnostic GMITTO3
- Fixed the K-rate of ClO+MO2 (personal comm - E Fleming)     [ALL mechanisms]
- Fixed typo in skohmek (resolving artifacts at lid)          [Pyro and JPL19 mechanisms]
- Fixed Phot reaction OCSg + hv = CO + SO2  (SO2 was missing) [Pyro  mechanism]
- Corrected the use of PyroCB OptDepth - now add to all the RH bins for BC
- Fixed LBS reactions in the Standard Mech (gamma values had been missing) [Standard mechanism]
- Revised an array-size, in CloudJ  [Minimal mechanism]

### Added

- Added pyroCb chemistry mechanism as new choice:  parallel_build.csh -mil -gmi_mechanism StratTrop_HFC_S_Pyro
- Added coupling of GOCART provided SU and BR surface area density and effective radius to chemistry through aerosol state
  NOTE: do_StratPyroHetChem is 'F' by default; this option requires a GOCART2G feature branch
- Added a reference for lightning NOx emissions files in ExtData yaml file; uncomment to use this option.
- Added GitHub Actions workflow for CI builds
- Added minimal strat chem mechanism as new choice:  parallel_build.csh -mil -gmi_mechanism StratTrop_Minimal
- Added "Standard" mechanism as new choice:  parallel_build.csh -mil -gmi_mechanism Standard
- Added GMI_MesoPhot routine to add Lyman-alpha photolysis (do_LymanAlpha: T by default)
- Added flux attenuation due to water vapor, in CloudJ photolysis
- Added callback functionality to get aerosol optical properties for photolysis from GOCART2G (do_CCM_OptProps: F by default)

### Changed

- Changed SO2 Fire emissions to be diurnal (non-zero-diff)
- Now accomodate up to 181 vertical levels in FastJX65 photolysis
- Small clean-up of condense.F90 (zero-diff)
- Default value for effective radius of Pyro and SO4v is now 1 instead of 0, because it may be used as a denominator
- Pyro  mechanism: Changed Thermal reaction ClONO2 + HCl = Cl2 + HNO3 - replaced product HNO3 with N2O5/2.0
- Pyro  mechanism: Changed the CARN volcano file to be the version from 2024
- Pyro  mechanism: Set default lbssad_opt to 6  (from GOCART2G)
- Pyro  mechanism: added another het reaction
- Changed the default Photolysis scheme to be CloudJ.

### Removed

- Removed references to Chem_Bundle (w_c), Chem_Array and Chem_Registry
- Removed support for Aerosols coming from old GOCART
- Eliminated chem_mask_klo/chem_mask_khi variables in GMI, not needed nor supported
- Removed the trap for high values of RCOOH, no longer an issue
- Removed all references to BCRealTime and usingGOCART_"XX" variables, not used

### Deprecated


## [1.4.0] - 2025-02-03

### Added

- StratTrop_JPL19 mechanism

### Removed

- got rid of do_wetchem switch


## [1.3.1] - 2025-01-21

### Added

- Added features required for the 2024 Hunga experiments, including treatment of SO4v, lbssad_opt 5 (for CARMA), and using sulfate surface area density and effective radius from the AERO state

### Changed

- Update GitHub actions to use v4


## [1.3.0] - 2024-05-07

### Fixed

- Set the reaction rates for certain ICE and NAT and STS reactions to zero when HCl < min-concentation; this helps prevent HCl problems.

### Added

- Capability to use 2D ExtData files as Boundary Conditions
- Added surface flux for CH2BR2 and CHBR3 in the HFC+S mechanism
- Added an automatic Br adjustment, based on the species present in the mechanism. CH3Br and CH2Br2 are changed, either by adding to Forced BC's or by scaling Emissions.

### Changed

- Updated CI to use new v2 orb
- Changed the Monthly Wrap sampling (in ExtData yaml) to hold values constant for the month (zero diff, since DMS currently does not use that sampling)
- Modified the starting date for several collections in ExtData yaml; now they cover a wider time range
- Extended SO2 fire flux (ExtData yaml) to include future years from SSP2-4.5
- Changed Forced Boundary Conditions to use the ExtData implementation by default (ASCII still supported); RefD1 and RefD2 BCs available via ExtData, use RefD2 by default.
- Now automatically scale CH2Br2 emissions by 1.8, when using the HFC+S mechanism, to account for missing Br
- Changed the tolerance for the SMV Gear solver; this helps with convergence


## [1.2.0] - 2023-12-07

### Fixed

- QQJK diag calc had bug, used time(t+dt) constituents ibstead of time(t) fields, fixed on 2023Jul19
- Fixed bug in Emissions and Deposition where SZA degrees was used instead of cosine(SZA)
- Fixed units for degassing volcano point emissions
- Improved handling of phot_opt cases; allows for phot_opt == 0 again
- Improved handling of sad_opt cases; allows for sad_opt == 0 again

### Added

- Capability for AERO_PROVIDER=GOCART2G data-driven (GOCART.data)
- Export OCS_JRATE for use by ACHEM

### Changed

- Update CI to use Baselibs default from the CircleCI orb
- Changed a few SAD reactions to use JPL 2019 approach
- ExtData now uses Benchmark G configuration
- Emissions including 2D, 3D and point source (volcano) now are done as in Benchmark G
- Isoprene scaling changed from 1 to 0.7
- Boundary condition file now includes HFCs, and no longer includes extra Br (when HFC mech is chosen)


## [1.1.0] - 2023-04-24

### Added

- Capability for AERO_PROVIDER=GOCART2G
- Capability for AERO_PROVIDER=GMICHEM
- Capability for AERO_PROVIDER=CARMA (uses GMICHEM right now)

### Changed

- Instead of calling the GMI routines for SZA (in Chem_Shared), now call a wrapper for the corresponding MAPL routine
- Changed default aerosdust filename (for case AERO_PROVIDER=GMICHEM)

### Removed

- Code that might have eventually run GOCART-like aerosols from within the GMI framework (note: doubtful this ever worked and would take significant effort to get working IMHO)

## [1.0.0] - 2023-01-18

### Added

- Initial release of GMI based on GMIchem_GridComp code from GEOSchem_GridComp v1.11.0
