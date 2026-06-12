# Conditional Decay Logic Designer — in-silico RNA AND-gate device design

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20673364.svg)](https://doi.org/10.5281/zenodo.20673364)

> Run it in your browser (no coding): **https://andgate-designer.streamlit.app**
> Developed by **Ravi Goyal, MD, PhD, Epigenuity LLC**. MIT License.

Designs a protein-free RNA **AND-gate** device that degrades a target transcript
**only where a disease-defining trigger RNA is present**. Name the **condition** that marks the cells to target and the **gene** to switch off in them; the tool assembles a device whose hairpin-ribozyme
**critical stem is completed only by the trigger** (a sensing domain), fused to a
**Staufen/STAU1-style decay adaptor** complementary to the target 3′UTR, then uses
ViennaRNA to predict the **OFF** (no trigger) vs **ON** (trigger present) states.

It reports:
- **Trigger-dependent activation** (ΔΔG on trigger binding — the conformational switch),
- **Single-nucleotide discrimination** (ΔΔG penalty for a 1-nt-mismatched trigger),
- **OFF-state sensing accessibility** (QC), and the **2×2 truth table**.

## Scope / honesty
This is **in-silico design + ON/OFF prediction only** (the sensing/ribozyme half,
which is computationally tractable). The adaptor's actual decay activity is a
Phase II wet-lab readout — precedented by **Staufen-mediated decay**, where a 3′UTR
element (Kim et al. 2005, *Cell*) or an lncRNA duplexing in trans (Gong & Maquat 2011,
*Nature*) recruits UPF1 to degrade even normal, non-PTC transcripts. **Not a medical device.**

## Install & run
```bash
pip install ViennaRNA numpy matplotlib pandas streamlit requests
streamlit run app.py            # web app
# or command line:
python3 andgate_designer.py --trigger KRAS_segment.fa --target PLK1_3utr.fa --out andgate.json
python3 make_andgate_figure.py andgate.json andgate.png
```

## Files
| File | Purpose |
|------|---------|
| `andgate_designer.py` | core: accessible-window selection, device assembly, OFF/ON folding, metrics, truth table |
| `make_andgate_figure.py` | OFF structure + activation/discrimination energy panel + truth table figure |
| `app.py` | Streamlit web app (fetch trigger/target by gene name or paste sequence) |

Part of the NIH TRDNT Challenge submission (Conditional Decay Logic, Epigenuity LLC).
