# moltenMetalBCR

Three-phase Eulerian modelling of methane decomposition in molten-metal bubble column reactors.

Companion repository of the manuscript

> R. L. Pagano, H. Yiu, A. Ozel, *Development of Three-Phase Eulerian Modelling for Methane Decomposition in Molten-Metal Bubble Column Reactors*, submitted to Chemical Engineering Science (2026).

It contains the custom OpenFOAM 13 libraries, the reduced-order model, the OpenFOAM cases, the post-processing scripts and the data behind every figure and table of the manuscript.

## Contents

| Folder | What it holds |
| --- | --- |
| `OFSrc/` | Custom libraries for OpenFOAM 13 (`multiphaseEuler` solver module), see below |
| `pythonModels/` | Reduced-order model (plug-flow column with hydrostatic pressure, gas expansion and the kinetics of Catalan and Rezaei 2022) and the scripts that produce its manuscript tables |
| `CatalanRezaeiData/` | Reference curves digitised from Catalan and Rezaei (2022), Fig. 3, and the measurements of Upham et al. (2017) |
| `OFSims/1DReactive...nx240_psi`, `..._psi_T1065` | One-dimensional Eulerian cases of the laboratory column at 1040 and 1065 °C (verification of the surface reaction against the reduced-order model) |
| `OFSims/quasi2DCampaign/generate3D.py` | Generator of all three-dimensional cases of the paper (laboratory column, mesh and size-group studies, column diameter and gas velocity matrix, mechanism controls); needs `generate.py` and the template case `OFSims/quasi2DReactive..._W100mm_highHoldup` |
| `OFSims/quasi2DCampaign/cases3D/` | Generated cases included for convenience: the laboratory column (1040 and 1065 °C, 2.5 mm mesh, and the 3.5 mm mesh) and the complete model for D = 0.10, 0.30 and 0.50 m at both gas velocities. The remaining cases are produced by the generator |
| `OFSims/quasi2DCampaign/postprocess3D.py`, `gci3D.py` | Post-processing of the function-object output into the manuscript tables (conversion from the argon balance, averages over the molten metal, axial and radial profiles, bubble size distributions, standard errors) and the mesh-convergence index |
| `OFSims/quasi2DCampaign/thermal/` | Heat-supply analysis: frozen-flow energy equation of the molten metal as a coded function object (`meltEnergy.py`, `meltEnergyRocks.py`), its post-processing (`analyse3D.py`, `table3D.py`), the energy demand per kilogram of hydrogen (`energyBalance.py`) and the coupled non-isothermal restart (`makeCoupledRocks.py`) |
| `OFSims/quasi2DCampaign/carbonProto/` | Carbon population balance restarts with nucleation at the primary size and turbulent aggregation (`make3Dcarbon.py`) and their analysis (`analyse3Dcarbon.py`) |
| `OFSims/make_of1d_profiles.py` | Profiles of the one-dimensional Eulerian case for the manuscript |
| `manuscriptCES/data/` | Data tables (pgfplots format, header row) of all figures and tables of the manuscript |
| `manuscriptCES/manuscriptCES.tex`, `refs.bib`, `figures/` | Manuscript source (elsarticle) and the pgfplots sources of its figures, which read `manuscriptCES/data/`, with the compiled `manuscriptCES.pdf` |

### Custom libraries (`OFSrc/`)

| Library | Purpose |
| --- | --- |
| `phaseSpecificSurfaceReactions` | Reaction rate `irreversiblePhaseSpecificSurfaceArrhenius`, a catalytic surface reaction proportional to the gas-liquid interfacial area of the Eulerian model, evaluated with the volume fraction of the continuous (molten metal) phase |
| `kOmegaSSTBIT` | k-omega SST model with the bubble-induced turbulence sources of Ma et al. (2017) and Liao et al. (2019) for a three-phase system |
| `wallLubricationBounded` | Tomiyama wall lubrication force bounded at half a bubble diameter from the wall |
| `sizeGroupsPositive` | Finite-volume constraint that resets a size-group distribution whose sum is not positive, which keeps the population balance bounded in nearly empty cells |
| `AkitaYoshidaDiameter` | Diameter model with the Akita and Yoshida (1974) correlation, used for the comparison with the column-scale closure |

Each library has its own `README.md` with the dictionary entries it understands.

## Requirements

- OpenFOAM 13 (The OpenFOAM Foundation, https://openfoam.org) with MPI.
- Python 3.9 or later. The reduced-order model uses the standard library only. The post-processing scripts use `numpy`.
- LaTeX with `elsarticle`, `pgfplots`, `siunitx` and `mhchem` to rebuild the manuscript and its figures from `manuscriptCES/data/` (`pdflatex manuscriptCES`, `bibtex manuscriptCES`, then `pdflatex` twice).

## Building the libraries

```sh
source /path/to/OpenFOAM-13/etc/bashrc
cd OFSrc
./Allwmake
```

The libraries are installed in `$FOAM_USER_LIBBIN` and are loaded by the cases through the `libs` entry of `system/controlDict`.

## Running the cases

One-dimensional Eulerian case (serial, a few hours):

```sh
cd OFSims/1DReactiveNiBi1040C_Catalan2022_TomiyamaCorrelated_PythonMatched_isothermal_surfaceReactionHWU_freeboard_nx240_psi
./Allrun
python3 ../make_of1d_profiles.py . --time 20 --out ../../manuscriptCES/data/of1d_profiles.dat
```

Three-dimensional cases:

```sh
cd OFSims/quasi2DCampaign
python3 generate3D.py --set all        # writes cases3D/<case> for the whole matrix of the paper
cd cases3D/c3D_upham_T1040_BITCB
./Allrun                               # blockMesh, topoSet, createPatch, setFields, decomposePar, foamRun
```

`Allrun` reads the number of ranks from `system/decomposeParDict`. The laboratory column runs on 8 ranks for about 15 hours (80 s of flow). The 0.30 and 0.50 m columns need 16 to 32 ranks for several days. `runCase.sh` is the Sun Grid Engine job script used on our cluster and needs editing for another scheduler.

Post-processing of a finished case (statistics from 40 s to the end of the run):

```sh
cd OFSims/quasi2DCampaign
python3 postprocess3D.py --tavg 40 --out results/c3D cases3D/c3D_upham_T1040_BITCB
```

## Reduced-order model

```sh
cd pythonModels
python3 catalan_1d_reactor.py --help     # single column, all options
python3 studies_1d.py                    # manuscript tables (Tomiyama drag, 1040 and 1065 °C, sensitivities)
python3 studies_ishii_zuber.py           # same with the Ishii and Zuber drag of the three-dimensional model
python3 studies_akita_yoshida.py         # bubble diameter from the Akita and Yoshida correlation
```

The scripts write their tables to `manuscriptCES/data/`.

## Notes

- The scripts `thermal/meltEnergyRocks.py`, `thermal/makeCoupledRocks.py` and `carbonProto/make3Dcarbon.py` stage restarts on our cluster through `ssh` and contain its paths and queue options. They document the procedure and need adapting elsewhere.
- The heat-supply and carbon analyses restart from the written fields of the finished hydrodynamic runs (several hundred megabytes per case), which are not part of this repository. They can be regenerated with the cases above.
- `CatalanRezaeiData/` holds values read from published figures for comparison only. Please cite the original papers (Catalan and Rezaei 2022, Upham et al. 2017) when using them.

## Licence

GNU General Public License v3.0 (see `LICENSE`), the licence of OpenFOAM from which the libraries derive.

## Citation

See `CITATION.cff`. Please cite the manuscript above when using this repository.
