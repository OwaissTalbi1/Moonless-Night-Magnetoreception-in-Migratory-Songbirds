# Is retinal cryptochrome 4a absorption sufficient for moonless-night magnetoreception?

Code and data for Talbi, Rishabh, Zadeh-Haghighi & Simon, *Is Retinal Cryptochrome 4a Absorption Sufficient for Moonless-Night Magnetoreception in Migratory Songbirds?*

## Start here

Open **[`walkthrough.ipynb`](walkthrough.ipynb)**. It goes through the paper step by step, explains each one, and shows the results. You can read it here without running anything.

To run it yourself:

```bash
pip install -r requirements.txt notebook
jupyter notebook walkthrough.ipynb
```

## What each file does

Each step can also be run by itself, in any order, for example `python step1_photon_budget.py`.

| File | Question it answers | In the paper | Time |
|---|---|---|---|
| `step0_check_data.py` | Is the data complete, and does it give the paper's numbers? | | seconds |
| `step1_photon_budget.py` | How many radical pairs form in one eye each second? | Fig. 1, Table 1 | seconds |
| `step2_rate_search.py` | Which reaction rates agree with the experiment? | Fig. 2A | 15–30 min |
| `step3_directional_response.py` | How much does the yield change with field direction? | Results, Methods | 20 min |
| `step4_yield_maps.py` | What does that look like for the two rate sets shown? | Fig. 2B | 1–2 min |
| `make_fig1.py`, `make_fig2.py`, `make_fig3.py` | Draw the figures. `make_fig3.py` also gives the detection times and required densities. | Figs. 1–3 | seconds |
| `check_angular_resolution.py` | Are the 15° and 5° results accurate? | Fig. 3 | seconds |
| `check_headings.py` | What if the bird can only compare directions by turning? | Methods, Discussion | 1 min |
| `check_rate_sets.py` | Is the chosen rate set also the best for small angles? | Methods | 20 min |

Add `--quick` to steps 2, 3 or 4 to repeat a few cases in under a minute.

The code shared by these scripts is in `src/`. The physics is in `src/spin_model.py`.

## Saved results and reruns

`data/results/` holds the results behind the paper. Every script starts from these. When you rerun a step, your version goes to `rerun/` and is compared with the saved one. The script then prints MATCHES or DIFFERS.

If you change something in a step and want the later steps to use it, copy your file from `rerun/` to `data/results/`.

## Where the data comes from

All in `data/raw/`:

- **Night sky**, `skytable.fits`: ESO SkyCalc sky model (Noll et al. 2012; Jones et al. 2013), bright moonless night. Settings: altitude 45°, April/May, first third of the night, PWV 2.5 mm, solar radio flux 228 sfu, ecliptic longitude 135° and latitude 0°, moonlight off, 300–800 nm in 0.1 nm steps.
- **A darker night sky**, `skytable_dark.fits`: the same, with solar radio flux 95 sfu and ecliptic latitude 90°.
- **Light lost in the eye**, `supplementary_material_OMT_bird_2021.xlsx`: Olsson et al. 2021, *J. Exp. Biol.* 224, jeb243129 ([figshare](https://doi.org/10.6084/m9.figshare.16634977)).
- **Sensitivity of the human eye**, `CIE_sle_photopic.csv`: CIE 2019 ([dataset](https://doi.org/10.25039/CIE.DS.dktna2s3)). Used only to express the sky brightness in lux.
- **CRY4a absorbance**: Xu et al. 2021, *Nature* 594, 535. The original file is not included. Step 1 uses the same curve, stored with our results. To start from the original, download **Source Data Fig. 1** (`41586_2021_3618_MOESM3_ESM.xlsx`) from the [article page](https://doi.org/10.1038/s41586-021-03618-9) and put it in `data/raw/`.

Two more inputs are written in the code: the magnetic-field effect read from Fig. 2a of Xu et al. 2021 (`step2_rate_search.py`), and the hyperfine and dipolar tensors of Benjamin et al. 2025 (`src/spin_model.py`).

## Licence

The code is under the MIT licence (see `LICENSE`). The files in `data/raw/` belong to their original authors. Please cite them if you use them.
