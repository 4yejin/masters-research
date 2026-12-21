
# Computational Research Portfolio

## Master's Research

### Development of a Neural Network Potential for Anode-Electrolyte Interfaces in Aqueous Zinc Ion Batteries

This research focuses on the development and validation of a system-specific high-dimensional neural network potential (HDNNP) to investigate atomistic phenomena at zinc anode–electrolyte interfaces.

The research workflow integrates DFT reference data generation, neural network potential training using SIMPLE-NN, validation against DFT and AIMD calculations, and application to large-scale molecular dynamics simulations.

## Research Workflow

| Stage | Description |
|---|---|
| [DFT Reference Data](./master/0_DFT_reference_data) | Generation of DFT reference datasets using VASP |
| [HDNNP Training](./master/1_HDNNP_training) | Symmetry function generation, preprocessing, and neural network training using SIMPLE-NN |
| [Potential Validation](./master/2_potential_validation) | Evaluation of energy, force, stress, and structural and dynamical properties |
| [Large-scale MD](./master/3_large_scale_MD) | Investigation of interfacial Zn ion migration and hydration coordination using electric-field-driven MD and SMD |

## Selected Analysis Codes

| Analysis | Description |
|---|---|
| [HDNNP Parity Plots](./master/2_potential_validation/1_RMSE/plot_2_parity.m) | Evaluation of energy, force, and stress predictions using RMSE, MAE, and R² |
| [Birch–Murnaghan EOS Fitting](./master/2_potential_validation/2_Zn_anode/3_EOS_and_bulk_modulus/fit_birch_murnaghan_eos.m) | Nonlinear fitting of energy–volume data to calculate equilibrium volume and bulk modulus |
| [Hydrogen-Bond Autocorrelation](./master/2_potential_validation/3_ZnSO4_electrolyte/3_continuous_H_bond_ACF/1_AIMD/2_fortran/hb_ACF.f90) | Continuous and intermittent hydrogen-bond autocorrelation analysis using Fortran and OpenMP |
| [MSD and Self-Diffusivity](./master/2_potential_validation/3_ZnSO4_electrolyte/4_MSD_and_diffusivity/analyze_msd_and_diffusivity.m) | Trajectory parsing, periodic boundary unwrapping, ensemble averaging, and diffusion coefficient calculation |
| [Interfacial Water Density](./master/2_potential_validation/4_anode_electrolyte_interface/1_density_profile/analyze_interfacial_water_density.m) | Trajectory-based calculation and comparison of interfacial water density profiles |
| [SMD Work and Hydration Coordination](./master/3_large_scale_MD/1_CN_and_SMD/analyze_smd_work_cn.m) | Synchronization of trajectory and pulling-work data with Zn ion hydration coordination |
| [Trajectory Preprocessing](./master/3_large_scale_MD/2_ion_addition_and_CN/parse_1_hydration_trajectories.m) | Extraction and preprocessing of Zn ion hydration data from large-scale MD trajectories |
| [Spatial Hydration Analysis](./master/3_large_scale_MD/2_ion_addition_and_CN/analyze_2_spatial_hydration_cn.m) | Spatially resolved statistical analysis of hydration coordination across multiple trajectories |

## Computational Tools

- **Simulation:** VASP, LAMMPS
- **Machine Learning Potential:** SIMPLE-NN
- **Scientific Programming:** MATLAB, Fortran, Python, Bash
- **High-Performance Computing:** Linux, MPI, OpenMP
- **Visualization:** OVITO, VESTA

## Scope of This Repository

This repository contains selected simulation inputs, training configurations, automation scripts, and post-processing codes used in my master's research.

It is intended to demonstrate my computational research workflow and technical experience rather than serve as a fully reproducible research package.

Some scripts retain file paths and HPC settings from the original research environment.

The complete training datasets, trained potential, raw trajectories, and full simulation results are not included.

The HDNNP was developed using the publicly available SIMPLE-NN package.

## Manuscript

Yejin Han and YongNam Ahn.
*Development of a Neural Network Potential for Anode-Electrolyte Interfaces in Aqueous Zinc Ion Batteries.*
Manuscript in preparation.

