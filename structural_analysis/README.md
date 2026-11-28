# SQLE structural analysis

Use the pinned [structural environment](../environments/structure.yml) for Figures 6–7 and S11–S12. The default calculation starts with archived screening poses and scores, six sets of processed per-frame coordinates and archived Amber energy components.

```sh
python run.py analyse drug
python run.py figure F6
python run.py figure F7
python run.py figure S11
python run.py figure S12
```

Outputs of the analysis are written to `.work/drug/`, and the corresponding figure PDFs to `.work/plates/`. The default module recalculates the parent-compound rankings, trajectory geometry and endpoint energy summaries from the included inputs. Drawing scripts use the frozen manuscript figure tables.

The optional scripts below operate on an already prepared workspace. Execute these scripts with the structural environment active, using the same working directory configured for `run.py`. The user supplies the executable paths for the separate scoring engines.

```sh
cd .work/drug_md
python primary_vina.py --out engines/vina
python rerun_engines.py gnina --executable /path/to/gnina --jobs 4 --batch-size 80 --out engines/gnina
python rerun_engines.py amber --executable /path/to/amber/bin/MMPBSA.py --jobs 6 --out engines/amber
python recalculate.py --primary-states engines/vina/primary_states.csv \
    --gnina-dir engines/gnina --amber-dir engines/amber --out results_from_engines
python verify_engine_figures.py --inputs inputs \
    --figure-6-data ../figures/F6/data --figure-7-data ../figures/F7/data \
    --gnina-dir engines/gnina --amber-dir engines/amber \
    --recalculated results_from_engines --out engine_figure_checks
```

Use Vina 1.2.7, GNINA 1.3.3 and AmberTools 24.8. The GNINA command groups fixed poses by receptor and adds an identifying SDF property to each temporary record. Each archived pose is checked by SHA-256 before scoring. Use `--batch-size 1` for separate GNINA invocations or `--sample SAMPLE_ID` to check one pose.

`verify_engine_figures.py` compares fresh GNINA scores and rankings against Figure 6b and the matched-control table. It compares fresh Amber frame energies, replicate means and quartiles against Figure 7e. See the [engine verification report](../validation/STRUCTURAL_ENGINES.md) for the runs and numerical results.

The original complete DCDs are external inputs to `extract_trajectories.py`. `run_production.py` is the separate OpenMM entry point for generating GPU trajectories.
