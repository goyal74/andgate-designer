#!/usr/bin/env python3
"""
Conditional Decay Logic Designer - web app (Epigenuity LLC)
===========================================================
Enter a trigger RNA (input A) and a target RNA / 3'UTR (input B) - by gene name
or sequence - and the tool designs an RNA-only AND-gate device, predicts its
OFF vs ON states with ViennaRNA, scores trigger-dependent activation and
single-nucleotide discrimination, and returns the device sequence + truth table.

Developed by Ravi Goyal, MD, PhD, Epigenuity LLC. In-silico design + ON/OFF
prediction only (sensing/ribozyme half); the decay step is a wet-lab readout
(Staufen-mediated decay precedent). Not a medical device.
"""
import streamlit as st
import matplotlib
matplotlib.use("Agg")
import andgate_designer as ad
import requests

st.set_page_config(page_title="Conditional Decay Logic Designer · Epigenuity LLC", layout="wide")

st.title("Conditional Decay Logic - RNA AND-gate device designer")
st.markdown("**Developed by Ravi Goyal, MD, PhD · Epigenuity LLC** &nbsp;·&nbsp; "
            "[github.com/goyal74/andgate-designer](https://github.com/goyal74/andgate-designer)")
st.caption("Name the **condition** that marks the cells you want to target and the **gene** to switch off "
           "in them — the tool designs an RNA device that degrades that gene **only in those cells**, then "
           "predicts its OFF (no condition) and ON (condition present) behavior. In-silico design only; "
           "confirm experimentally.")


def fetch_by_name(symbol, species="homo_sapiens", timeout=25):
    symbol = (symbol or "").strip()
    if not symbol:
        return None
    try:
        b = "https://rest.ensembl.org"
        r = requests.get(f"{b}/lookup/symbol/{species}/{symbol}", params={"expand": "1"},
                         headers={"Content-Type": "application/json"}, timeout=timeout)
        if r.ok:
            g = r.json(); tid = (g.get("canonical_transcript") or "").split(".")[0]
            if not tid and g.get("Transcript"):
                tid = g["Transcript"][0]["id"]
            if tid:
                s = requests.get(f"{b}/sequence/id/{tid}", params={"type": "cdna"},
                                 headers={"Content-Type": "text/x-fasta"}, timeout=timeout)
                if s.ok and s.text.lstrip().startswith(">"):
                    return "".join(l for l in s.text.splitlines() if not l.startswith(">"))
    except Exception:
        pass
    return None


def resolve(text, name, label):
    if name.strip():
        seq = fetch_by_name(name)
        if not seq:
            st.error(f"Could not find '{name}' as a gene. Use a gene symbol (e.g. ERBB2, KRAS), pick a condition from the dropdown, or paste a sequence under Advanced."); st.stop()
        st.success(f"Fetched {label}: {name} ({len(seq)} nt)")
        return seq
    return text


DEMO_TRIG = "GGCAUUGAGGCAGCCAGCGCAUUGGCCAUUACGGGUUUCCC"
DEMO_TARG = "AUACCCUAAUGUGAUGAACAGGUUUACACGUGGGCAUAUUU"


def _load_example():
    st.session_state.tA_name = "KRAS"
    st.session_state.tB_name = "PLK1"
    st.session_state.tA_seq = ""
    st.session_state.tB_seq = ""


# Common condition -> (marker/trigger gene, target gene to switch off).
# The marker is the molecular signal the device senses; selectivity is best when it is
# cell-restricted (a fusion, lineage, or oncofetal transcript). PLK1/KIF11 are pan-essential
# "kill" targets for cancer; DM1 targets its own toxic transcript.
CONDITIONS = {
    "— choose a condition —": ("", ""),
    "Breast cancer (HER2+)": ("ERBB2", "PLK1"),
    "Breast cancer (ER+)": ("ESR1", "PLK1"),
    "KRAS-driven cancer (lung / colorectal / pancreatic)": ("KRAS", "PLK1"),
    "EGFR-mutant lung cancer": ("EGFR", "PLK1"),
    "Prostate cancer": ("KLK3", "PLK1"),
    "Melanoma": ("MLANA", "PLK1"),
    "Neuroblastoma": ("MYCN", "KIF11"),
    "Hepatocellular carcinoma": ("AFP", "PLK1"),
    "Myotonic dystrophy (DM1)": ("DMPK", "DMPK"),
}


def _apply_condition():
    k = st.session_state.get("cond_pick", "")
    marker, target = CONDITIONS.get(k, ("", ""))
    if marker:
        st.session_state.tA_name = marker
        st.session_state.tB_name = target
        st.session_state.tA_seq = ""
        st.session_state.tB_seq = ""


with st.sidebar:
    st.markdown("**Kill one cell type, spare the rest.** Name the *condition* that marks the cells you "
                "want to target, and the *gene* to switch off in them — the device acts **only** where the "
                "condition is present.")
    st.button("⚡ Load an example", on_click=_load_example, use_container_width=True)
    st.divider()

    st.subheader("① Condition — which cells to target")
    st.selectbox("Start from a condition (fills the genes below)", list(CONDITIONS.keys()),
                 key="cond_pick", on_change=_apply_condition)
    st.caption("…or type a marker gene directly. The device senses one specific **transcript** present in "
               "the target cells — a disease name alone is not a molecule. Selectivity is best when that "
               "transcript is cell-restricted (a fusion, lineage, or oncofetal marker).")
    tA_name = st.text_input("Condition / marker gene", placeholder="e.g. ERBB2, KRAS, DMPK", key="tA_name")
    st.divider()

    st.subheader("② Gene to switch off")
    st.caption("The gene the device degrades — **only in the cells above** "
               "(e.g. an essential survival gene, to kill the targeted cells).")
    tB_name = st.text_input("Target gene", placeholder="e.g. PLK1", key="tB_name")
    st.divider()

    with st.expander("Advanced — paste RNA sequences / settings"):
        tA_seq = st.text_area("Condition RNA (instead of a name)", height=64, key="tA_seq")
        tB_seq = st.text_area("Target RNA / 3'UTR (instead of a name)", height=64, key="tB_seq")
        reco = st.slider("Recognition window (nt)", 10, 24, 16)
    go = st.button("Design device", type="primary", use_container_width=True)
    st.caption("© 2026 Epigenuity LLC · MIT License")

if go:
    with st.spinner("Resolving sequences…"):
        trig = resolve(tA_seq, tA_name, "condition")
        targ = resolve(tB_seq, tB_name, "target gene")
    if not trig or not targ:
        st.error("Name both a condition gene and a target gene (or paste sequences under Advanced)."); st.stop()
    with st.spinner("Designing device and folding OFF/ON states…"):
        r = ad.design(trig, targ, reco=reco)
        import tempfile, json, os
        jp = tempfile.NamedTemporaryFile("w", suffix=".json", delete=False)
        json.dump(r, jp); jp.close()
        import make_andgate_figure as mf
        fig_path = jp.name + ".png"
        mf.draw(jp.name, fig_path, "Conditional Decay Logic - in-silico AND-gate design")

    c1, c2, c3 = st.columns(3)
    c1.metric("Trigger-activation ΔΔG", f"{r['activation_ddG_kcal']:.0f} kcal/mol")
    c2.metric("Single-nt discrimination ΔΔG", f"{r['discrimination_ddG_kcal']:.1f} kcal/mol")
    c3.metric("OFF sensing accessibility", f"{r['sensing_off_accessibility']:.2f}")

    st.image(fig_path, use_container_width=True)

    st.subheader("Designed device")
    st.code(r["device_5to3"], language="text")
    st.markdown(
        f"- Sensing domain (completes the ribozyme stem when trigger present): `{r['sensing_domain_5to3']}`\n"
        f"- Decay adaptor (STAU1-style, vs target 3'UTR): `{r['decay_adaptor_5to3']}`\n"
        f"- Trigger recognition window: `{r['trigger_window_5to3']}`  ·  Target window: `{r['target_window_5to3']}`")
    st.download_button("Download design (JSON)", open(jp.name).read(), file_name="andgate_design.json")
    st.info("In-silico design + ON/OFF prediction only. The decay step is a Phase II wet-lab readout "
            "(Staufen-mediated decay precedent: Kim 2005; Gong & Maquat 2011). Confirm experimentally.")
else:
    st.write("**New here?** Click **⚡ Load an example** in the sidebar, then **Design device** — or name "
             "your own two genes:")
    st.markdown(
        "- **① Condition** — which cells to target: a gene/transcript present only in the cells you want "
        "to act on (an oncogenic driver, a fusion, a toxic repeat RNA).\n"
        "- **② Gene to switch off** — what to degrade, but only in those cells (e.g. an essential survival "
        "gene, to kill the targeted cells).\n\n"
        "The tool returns the designed RNA-only device, its predicted OFF/ON states, the condition-dependent "
        "activation energy, single-nucleotide discrimination, and the 2×2 truth table.")

st.divider()
st.caption("Conditional Decay Logic Designer · Developed by **Ravi Goyal, MD, PhD, Epigenuity LLC** "
           "(Tucson, AZ) · © 2026 Epigenuity LLC · MIT License")
