# Shape Optimization Using Parametric Reduced Order Models: Applications to Soft Robots

This repo contains the code of the paper *Shape Optimization Using Parametric Reduced Order Models: Applications to Soft Robots* by Mathieu Dubied, Paolo Tiso, and Robert K. Katzschmann ([arXiv:2511.01031](https://arxiv.org/abs/2511.01031)).

The code uses a slightly modified version of the FEM code YetAnotherFEcode (https://github.com/jain-shobhit/YetAnotherFEcode, https://zenodo.org/records/15257935), included as a submodule (clone with `git clone --recurse-submodules`), and implements the algorithm presented in the paper.

## Requirements and installation

The main part of the code runs on Matlab, and tensors are constructed using Julia. To ensure compatibility between the two programming languages, the Mex package is used (https://juliapackages.com/p/mex). This code was tested with the following setup

1. Install Matlab2020b
2. Install version 1.9.2 of Julia from https://julialang.org/downloads/oldreleases/
3. Install Matlab.jl package in Julia from https://juliapackages.com/p/matlab.
  First, make sure to load the Julia package manager:
   ```julia
   using Pkg
   Pkg.add("MATLAB")
   ] build MATLAB
   ```
   To test the installation, run
   ```julia
   using MATLAB
   mat"2*2"
   ```
4. Install Mex.jl package (https://juliapackages.com/p/mex) in Julia.  
   First, build the package:
   ```julia
   ] build Mex
   ```
   Restart Julia and add the Julia path to Matlab. To test the installation run the following in Matlab terminal:
   ```matlab
   jl.eval('2+2')
   ```
Notes:
- If a Julia script is changed, close and re-open MATLAB to see the changes.
- For the Julia call in yetAnotherFEcode to work, you may need to install TensorOperations.jl.
If required, an error message will indicate this.
- Mathematica is used to obtain analytical tensors describing the hydrodynamic drag force, as functions. The Mathematica code does not need to be re-run as the tensors are stored as Matlab functions in `src/Hydrodynamics/3D/TET4D4-tensors`.

## Code description

Run `startup.m` first. The examples of the paper are in `examples/`. The prefix gives the type of study and the second word the case study:
- `A_*`: model comparisons (FOM, ROM, PROM, and measurements for the beam).
- `B_*`: shape optimization, including the comparisons with ROM finite differences and Nelder–Mead.
- `C_*`: co-optimization of the fish shape and actuation amplitude.

| Case study | Section | Main scripts |
|---|---|---|
| Clamped soft beam | VI | `A_beam_FOM_PROM_real.m`, `A_beam_model_variants.m`, `B_beam_light_beam_linear.m`, `B_beam_light_beam_nonlinear.m`, `B_beam_finite_difference.m` |
| Actuated soft finger | VII | `B_finger_force.m`, `B_finger_grid.m` |
| Soft robotic fish | VIII | `A_fish_FOM_PROM_comparison.m`, `B_fish_shape_optimisation.m`, `B_fish_FD_ROM_comparison.m`, `C_fish_co_optimisation.m` |
| ROB selection (fish) | App. C | `A_fish_appendix.m` |

The `*_figures.m` and `*_numerical_values.m` scripts produce the figures and the values reported in the paper from the saved results in `examples/Results/`, without new simulations.

The algorithm is implemented in `src/`, with the main file `src/Optimization/optimise_shape_3D.m` (fish) and its static counterparts `optimise_shape_beam_static.m` and `optimise_shape_finger_static.m`.

## AI usage statement

An AI coding assistant (Claude Code, Anthropic) was used to help write and restructure parts of the code, in particular the example, figure, and post-processing scripts, and this README. All code and results were reviewed and verified by the authors to the best of their knowledge.
