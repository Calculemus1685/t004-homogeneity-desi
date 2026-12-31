# T004 — Is the galaxy distribution homogeneous on any observed scale?

Python 3 with numpy, scipy, astropy, healpy (environment `agsci`); `python` below means that interpreter. Run from this directory. `P=$PWD`.

| step | command | output |
|---|---|---|
| DESI catalogues, reduced | `python -I code/fetch_desi.py $P` | `data/desi/VERSION/SAMPLE/COLUMN.npy`, `data/download_log.json` |
| H's released measurements | `python -I code/fetch_zenodo.py $P` | `data/howlett/*`, `data/download_log_zenodo.json` |
| headers only | `python code/peek_header.py v1.5/FILE.fits` | screen (uses data.desi.lbl.gov; see ASSUMPTIONS A1) |
| digitise S Figs 4c, 9a | `python code/digitise_slb.py literature/slb/src results/slb_digitised.json` | that file |
| distance convention, geometry | `python code/geometry_check.py results/slb_digitised.json results/geometry_check.json` | that file |
| sample identification | `python -I code/identify_samples.py $P results/sample_identification.json`, likewise `2`, `3` | those files |
| integrity of all reduced columns | `python -I code/check_downloads.py $P results/download_check.json` | that file |
| our reading of H's spline fit, on H's tables | `python -I code/check_h_fit.py $P results/h_fit_check.json` | that file |
| drop duplicate random columns (run once after fetch) | `python -I code/dedupe_randoms.py $P` | edits the log |
| **phase 2** build the counter | `mkdir -p code/build; gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o code/build/libspheres.so code/spheres.c -lm` | `code/build/` |
| tests with known answers | `python code/test_estimators.py $P PART`, PART = counter box profile wedge xi lognormal fractal_free fractal_centre fractal_far observer | `results/tests/PART.json` |
| trial mocks for the amplitude | `python code/run_mocks.py $P LRG_NGC b 0 2 --amp 1.8 --outdir T/LRG_NGC_b`; the same for `a`, and for BGS215_NGC (b 0 5, a 0 4) | directory T |
| clustering amplitude | `python code/fit_amplitude.py $P T 1.8 results/amplitude.json` | that file |
| all mocks, all estimators (about 2 h, restartable) | `bash code/run_all_mocks.sh $P python` | `results/mocks/SAMPLE_CLASS/SEED.npz` |
| recovery tables | `python code/recovery.py $P results/recovery.json results/recovery.md` | those files |
| packed copy of the mocks; H2, fractal half (D16) | `python code/pack_and_h2.py $P` | `results/mocks_packed.npz`, `results/h2_fractal_side.json` |
| **phase 3** which half of the LRGs S used | `python code/identify_lrg_half.py $P results/lrg_half.json` | that file |
| marker centres in S Figs 4c, 9a (LRG) | `python code/refine_digitisation.py literature/slb/src results/slb_digitised.json results/slb_lrg_markers.json` | that file |
| procedure S on DESI, compared with the figures (30 s) | `python code/measure_slb.py $P results/data_slb.json 20` | that file |
| procedure H on DESI, one sample (10-65 s) | `python code/measure_howlett.py $P results/data_howlett TAG`, TAG = BGS, LRG1, LRG2, LRG3 with _NGC or _SGC | `results/data_howlett/TAG.json` |
| bias from few randoms; other draws of randoms | the same with `T004_THIN=0.5` (LRG2_NGC), `T004_SEED=2`, `3` (BGS_NGC) | `TAG_thin0.5.json`, `TAG_seed2.json`, `TAG_seed3.json` |
| R_H from our tables | `python code/fit_howlett_data.py $P results/data_howlett_fit.json` | that file |
| **phase 4** build the four-weight counter | `mkdir -p code/build; gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC -o code/build/libspheres4.so code/spheres4.c -lm` | `code/build/` |
| checks of the exchange code (1 min) | `python code/test_exchange.py $P` | screen; exit code 1 if one fails |
| density against redshift | `python code/radial_density.py $P results/radial_density.json` | that file; needed by the VL5z mocks |
| VL5 on the whole cap; its clustering amplitude (20 s) | `python code/vl5_cap.py $P results/vl5_cap.json` | that file; needed by the VL5z mocks |
| exchange of steps on DESI, five independent parts (1-5 min each) | `python code/exchange_data.py $P PART`, PART = LRG_NGC VL5_R25 BGS215_NGC chain_r25 chain_cap | `results/exchange_data/PART.json` |
| same centres at every radius (1 min) | `python code/fixed_centres.py $P results/fixed_centres.json` | that file |
| exchange of steps on the mocks (about 1.2 h, restartable) | `bash code/run_exchange_mocks.sh $P python` | `results/mocks_exchange/SAMPLE_CLASS/SEED.npz` |
| which step carries it, error calibration, decision rules | `python code/exchange_analysis.py $P results/exchange.json results/exchange.md` | those files, and `results/mocks_exchange_packed.npz` |
| **phase 5** variations of sample, volume, sky region, distance law: galaxies (1 min) | `python code/vary.py $P data` | `results/vary_data.json` |
| the same on homogeneous mocks (about 40 min, restartable) | `bash code/run_vary_mocks.sh $P python` | `results/mocks_vary/CAP/SEED.npz` |
| fractals that end, and mixed ones (about 2 h, restartable) | `bash code/run_reach_mocks.sh $P python [WORKERS] ["CLASSES"]` | `results/mocks_reach/CLASS/SEED.npz` |
| Sylos Labini & Antal's estimator on DESI's random points (1 min) | `python code/s_on_randoms.py $P results/s_on_randoms.json` | that file |
| headline slopes recounted without the pipeline (1 min) | `python code/recount.py $P results/recount.json` | that file |
| moving against fixed centres in every region (1 min) | `python code/fixed_centres_ranges.py $P results/fixed_centres_ranges.json` | that file; needs `vary_data.json` |
| evaluation of phase 5 | `python code/selfcheck_analysis.py $P` | `results/vary.json`, `reach.json`, `selfcheck.md`, `mocks_vary_packed.npz`, `mocks_reach_packed.npz` |
| **revision** the largest spheres on both distance scales (10 s) | `python code/largest_spheres.py $P results/largest_spheres.json` | that file |
| errors of the points in Figure 1 (30 s) | `python code/density_errors.py $P results/density_errors.json METHOD`, METHOD = S, H | `results/density_errors_METHOD.json` |
| the mixed catalogues again on 100 new fields (about 40 min, restartable) | `bash code/run_reach_check.sh $P python [WORKERS]` | `results/mocks_reach_check/CLASS/SEED.npz` |
| their evaluation | `python code/reach_check.py $P` | `results/reach_check.json`, `mocks_reach_check_packed.npz` |
| every number meant for the paper against `results/` | `python code/check_numbers.py $P` | `results/paper_numbers.json`; exit code 1 if one differs |
| **phase 6** figures of the paper | `python code/make_figures.py $P` | `report/figures/*.pdf` |
| the paper and its metadata (runs `check_numbers.py` first and stops if a number differs) | `python code/make_draft.py $P` | `report/draft.tex`, `report/paper.json`, `code/COMMANDS.md`, `code/CHECKSUMS.txt` |
| build | `cd report && pdflatex draft && pdflatex draft && pdflatex draft` | `report/draft.pdf` |

`T004_THREADS` sets the threads per process (default 10). `data/cache/` holds the selection grids; delete it after changing `Survey` in `lib.py`.

`fetch_desi.py` needs DESI's checksum lists in `data/checksums/`. `fetch_zenodo.py` needs `literature/zenodo/record.json`.

`sha256sum -c code/CHECKSUMS.txt`, run in the top directory, checks that programs, results and working files are those of the paper; the paper prints the checksum of that list.
