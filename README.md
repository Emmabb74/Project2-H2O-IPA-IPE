# CHE 5321 – Project 2: H2O + IPA + IPE ternary system

Python code and data behind the Project 2 report, which models the water + isopropanol (IPA) + diisopropyl ether (IPE) system with **NRTL-PR** and **CPA** in Aspen Properties V11.

**Authors:** Emmanuel Balderas Barrales, Juan Alberto Franco Hernández, Aaron Lozano

**What the repository contains**
- The Aspen results, exported as text files (`data/`).
- The experimental data used in the report (`data/`).
- `make_figures.py`, which rebuilds Figures 1–3 of the report and prints every number in Table 4.
- `check_parameters.py`, which runs the independent NRTL and CPA checks of Section 4.1.

The Aspen file itself (`Simulation Tenary.apwz`) is attached to the report, not stored here. **You don't need Aspen to run this code**, because the Aspen results it uses are already in `data/`. You only need Aspen Properties V11 to open the `.apwz` file or to recalculate those results.

## 1. Install (once)
You need Python 3.8 or newer. In a terminal, open this folder and run:

    pip install -r requirements.txt

This installs numpy, matplotlib and scipy. On Windows you can also use the Anaconda Prompt, which already has all three.

## 2. Run

    python make_figures.py        # Figures 1-3 -> figures/ ; prints the Table 4 metrics
    python check_parameters.py    # independent NRTL and CPA checks of Section 4.1

Run the scripts from this folder and keep the `data/` folder next to them.

## 3. What is in `data/`
| File | Where it comes from |
|---|---|
| `ternary_envelope_NRTL.txt` | Aspen `Simulation Tenary.apwz` → Analysis TERDI-1 (NRTL-PR) → Results → Phase Envelope tab (MOLEFRAC WATER, MOLEFRAC ISOPR-01) |
| `ternary_envelope_CPA.txt` | Same as above, from Analysis TERDI-2 (CPA) |
| `NRTL_WIPA.txt`, `CPA_WIPA.txt` | Aspen binary analyses W-IPR-NR / W-IPR-C (Pxy, 25 °C), Results table (x, P in bar, y) |
| `NRTL_IPAIPE.txt`, `CPA_IPAIPE.txt` | Aspen binary analyses IP-IP-NR / IP-IP-C (Pxy, 40 °C) |
| `water_IPE_VLLE.txt` | Aspen binary analyses W-DII-NR / W-DII-C (vapor-liquid-liquid, 25 °C) |
| `frere_tableI_binodal_wt.txt` | Frere (1949), Table I, binodal curve in weight percent |
| `frere_tableII_tielines_mol.txt` | Frere (1949), Table II tie lines in mole fraction (Aspen data set TERNARY) |
| `exp_water_IPA_WIPR.txt` | NIST TDE data set W-IPR (Sazonov 1986), stored in the Aspen file |
| `exp_IPA_IPE_IPRDII.txt` | NIST TDE data set IPR-DII (Chamorro et al. 2002), stored in the Aspen file |
| `water_IPE_solubility_exp.txt` | Data sets W-DII, W-DII2, W-DII3 and the end points of Frere Table I |

## 4. How the ternary diagram is made
1. **Model curves:** Aspen Properties → Analysis → Ternary Diagram, with liquid-liquid phases at 25 °C and 1.01325 bar. TERDI-1 uses NRTL-PR and TERDI-2 uses CPA. Aspen traces the two-liquid boundary (the phase envelope), and that table was exported.
2. **Experimental points:** Frere's weight percents are converted to mole fractions with x_i = (w_i/M_i) / Σ(w_j/M_j).
3. **Plotting on the triangle:** each composition is drawn at X = x_water + x_IPA/2 and Y = (√3/2)·x_IPA, which puts IPE, water and IPA at the corners.
4. **Error:** for each experimental point, the error is its shortest distance to the model curve in the (x_water, x_IPA) plane.
