# wwpMC

[![arXiv](https://img.shields.io/badge/arXiv-2501.01234-b31b1b.svg)](https://arxiv.org/abs/2612.24392)

> Refactored from my hand-written private
> implementation using [Claude Code](https://claude.com/claude-code).

`wwpMC` is a Mathematica Monte Carlo code that computes dipole-subtracted real-emission
cross sections and integrated dipole terms for electroweak 2→2 processes with an additional
photon. It implements the dipole subtraction terms for photon emission off W bosons
(final-final and final-initial) proposed in $`\nu`$ and $\nu$

> S. Dittmaier, M. Reyer, *Dipole subtraction for photon radiation off W bosons,*
> [arXiv:2612.24392](https://arxiv.org/abs/2612.24392),

together with the fermion dipoles of [hep-ph/9904440](https://arxiv.org/abs/hep-ph/9904440)
that serve as surrogates and for the initial-state electron. It reproduces all `wwpMC`
results of the paper for

* ν<sub>e</sub> ν̄<sub>e</sub> → W⁺ W⁻ γ (FF W-boson dipoles, Sect. 5.2, Table 1, Figs. 1, 3),
* γ e⁻ → W⁻ ν<sub>e</sub> γ (FI W-boson dipole + IF fermion dipole, Sect. 5.3, Table 2, Figs. 5, 6).

## Requirements

| for | software (versions used for the paper) |
|---|---|
| everything | Mathematica 13 (`wolframscript`), [FeynCalc](https://feyncalc.github.io) 9.3.1 with FeynArts 3.11 |
| MC integration | [Cuba](https://feynarts.de/cuba) 4.2.2 (MathLink executable `Vegas`) |
| real-emission matrix elements | [FeynArts](https://feynarts.de) 3.11/3.12, [FormCalc](https://feynarts.de/formcalc) 9.10 |
| FormCalc C code (optional cross-checks) | [LoopTools](https://feynarts.de/looptools) 2.16, gcc/g++/gfortran, GNU make |
| plots / tables | python3, numpy, matplotlib |

Paths to external tools are taken from environment variables (defaults in brackets):

```sh
export WWPMC_CUBA_VEGAS=/path/to/Cuba-4.2.2/bin/Vegas     # [~/local/Cuba-4.2.2/bin/Vegas]
export WWPMC_LOOPTOOLS_LIB=/path/to/LoopTools/<arch>/lib   # [~/local/LoopTools/lib]
export WWPMC_FORMCALC_TOOLS=/path/to/FormCalc/tools        # [~/local/FormCalc/tools]
```

## Installation

1. Make the Mathematica packages in `packages/` known to Mathematica (symlinks into
   `$UserBaseDirectory/Applications`, also used by the parallel kernels):
   ```sh
   ./install.sh
   ```
2. Generate the FormCalc helicity amplitudes of the real-emission matrix elements |M₁|². The
   setups compile them in machine precision for the MC integrations (`realME2`) and evaluate
   them in high precision for the trajectories (`realME2Helicity`):
   ```sh
   packages/EvalFormCalcME2/MathematicaInternalFormCalcME2s/mk_helicity_amps.sh
   ```
3. *(optional, cross-checks)* Build the FormCalc C code of |M₁|² (`realME2CalcFeynAmp`):
   ```sh
   packages/EvalFormCalcME2/CompiledFormCalcME2s/compile_all.sh
   ```

The FeynCalc Born matrix elements |M₀|² (with one W polarization vector kept open, as needed
for T₀^μ T₀^ν*, unitary gauge) are shipped in `packages/EvalFeynCalcME2/FeynCalcME2s/{nunuWW,PeWnu}`;
they can be regenerated with `packages/EvalFeynCalcME2/FeynCalcME2s/mk_all_mes.sh`.

## Reproducing the paper

All Mathematica scripts can be run from the repository root with `wolframscript` or opened and
evaluated in the front end. The integration drivers are steered by variables defined before
loading them: `subtraction` (`"wBoson"`: W-boson dipoles, `"fermion"`: fermion surrogate
dipoles), `nVegasIntegration` (10⁷ by default, 10⁶ for the runs behind the "cloud" plots
of Figure 2 and Figure 6), `nVegasWarmup`, `nVegasEventgen`, `useMultithreading` and `nKernels`.

```sh
# example: one entry of Table 1
wolframscript -code 'subtraction="fermion"; Get["integration/integrate_nunuWW_RS.m"]'
```

| paper | script | settings |
|---|---|---|
| Table 1, σ_RS | `integration/integrate_nunuWW_RS.m` | `subtraction` ∈ {`"wBoson"`, `"fermion"`} |
| Table 1, σ_I,fin | `integration/integrate_nunuWW_I.m` | same |
| Table 2, σ_RS | `integration/integrate_PeWnu_RS.m` | same |
| Table 2, σ_I,endp,fin | `integration/integrate_PeWnu_I.m` | same |
| Table 2, σ_I,conv | `integration/integrate_PeWnu_KP.m` | same |
| Tables 1, 2, σ_R,fin | `python3 integration/combine-RSI.py [--points 1M]` | sums the above |
| Fig. 1 | `trajectories/nunuWWP_trajectories.m`, then `python3 plotting/plot_figures.py traj` | |
| Fig. 5 | `trajectories/PeWnuP_trajectories.m`, then `python3 plotting/plot_figures.py traj` | |
| Fig. 3 | `integration/integrate_nunuWW_RS.m`, then `python3 plotting/plot_figures.py clouds` | both `subtraction`, `nVegasIntegration=10^6` |
| Fig. 6 (wwpMC) | `integration/integrate_PeWnu_RS.m`, then `python3 plotting/plot_figures.py clouds` | both `subtraction`, `nVegasIntegration=10^6` |

The drivers run a warmup (10⁵ points) and the integration; the RS drivers continue with 10⁵
further points whose |M₁|²/|M_sub|² values are written to `plotting/data/` for the cloud
plots. Results and Vegas state files go to `integration/output/<process>_<part>/`; an
interrupted integration continues from its state file. Use `--usetex` for LaTeX-typeset plots
and `--format pgf` for the format used in the paper.

The results of the published runs are contained in `reference-results/`:

```sh
python3 integration/combine-RSI.py --dir reference-results               # 10^7 points
python3 integration/combine-RSI.py --dir reference-results --points 1M   # 10^6 points
```

The Sherpa results and the σ_R,fin comparison figures (Figs. 2, 4, 7 and the Sherpa panels of
Fig. 6) are not part of this repository.

## Where to find what

| paper | code |
|---|---|
| parameters, G_μ scheme | `setup/Common.m` (`smParameters`), `setup/{nunuWWP,PeWnuP}.m` (`smInputs`) |
| cuts | `setup/{nunuWWP,PeWnuP}.m` (`cut`), `PhaseSpace.m` (`beamAngleCut`, `pseudoRapidityCut`) |
| dipole variables y, z, x, mappings Φ̃₀ (FF, FI, IF) | `DipoleIngredients/DipoleKinematics.m` (`dipoleVariableRules`) |
| Sudakov decomposition, n^μ, k_⊥, g̃_L | `DipoleKinematics.m` (`dipoleNSud`, `dipoleKTSud`, `dipoleGL`) |
| g^(sub)_{Wj,μν}, g^(sub)_{Wa,μν}| `DipoleIngredients/SplittingFunctions.m` (`wBosonDipoleFF`, `wBosonDipoleFI`) |
| surrogate fermion dipoles (FF, FI), IF fermion dipole | `SplittingFunctions.m` (`fermionDipoleFF`, `fermionDipoleFI`, `fermionDipoleIF`) |
| one dipole term \|M_sub,ij\|² | `DipoleIngredients/DipoleTerms.m` (`getDipoleTerm`) |
| \|M₁\|²−\|M_sub\|² | `DipoleTerms.m` (`getRS`), `integration/integrate_*_RS.m` |
| integrated dipoles in dimensional regularization (App. A) | `DipoleIngredients/IntegratedDipoles/*.m`, `IntegratedDipoleTerms.m` (`getIntDipoleTerm`) |
| x-convolution kernels 𝒢(P²_ia,x) | `IntegratedDipoles/*-plusDist.m`, `IntegratedDipoleTerms.m` (`getPlusDistTerm`) |
| x convolution at fixed P²_ia | `PhaseSpace.m` (`vegasIntegrateConvolution`, `mkReducedBornFI`), `integration/integrate_PeWnu_KP.m` |
| Goldstone-boson Born matrix elements | Ward identity ε → p/M_W, `setup/Common.m` (`goldstoneME2`) |
| 3-body phase-space parametrizations (App. B) | `PhaseSpace.m` (`mk3BodyPSPoint`, `vegasIntegrate3Body`) |
| phase-space trajectories | `trajectories/Trajectories.m`, `PhaseSpace.m` (`psPointsFromParams`) |

Conventions: the dipole splitting functions are implemented in the CSDT/Sherpa normalization
(factor 1/(2 p_i k) [/x] and coupling 8πα pulled out); integrated dipoles are given in
dimensional regularization for the soft singularity, and only their finite parts (μ = √s)
enter σ_I,fin. The Born matrix elements in the dipole terms are evaluated in unitary gauge.

## Layout

```
packages/            Mathematica packages (linked by install.sh)
  WwpmcHelpers/        file locations, numeric tests
  ExplLorentzAlgebra/  explicit four-vector algebra
  PhaseSpace/          phase-space points and parametrizations, Vegas integrations, cuts
  EvalFeynCalcME2/     evaluation of the FeynCalc |M_0|^2; FeynCalcME2s/: Born MEs and generators
  EvalFormCalcME2/     evaluation of the FormCalc |M_1|^2 (helicity amplitudes; C code for cross-checks)
  DipoleIngredients/   differential and integrated dipole terms
setup/               processes: parameters, matrix elements, cuts, dipoles
integration/         MC integration drivers, combine-RSI.py
trajectories/        phase-space trajectories into the soft and collinear regions
plotting/            plot_figures.py (data/ and plots/ are created by the scripts)
reference-results/   Vegas results of the published runs
```

## License

`wwpMC` is released under the [MIT License](LICENSE). The external tools it uses (FeynCalc,
FeynArts, FormCalc, LoopTools, Cuba, Mathematica) are not part of this repository and come
with their own licenses. If you use `wwpMC` in scientific work, please cite the paper above.
