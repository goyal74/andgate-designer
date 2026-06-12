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
st.caption("Enter a trigger RNA (input A) and a target RNA / 3'UTR (input B). The tool designs an "
           "RNA-only AND-gate device whose ribozyme is completed only by the trigger, then predicts "
           "OFF vs ON states. In-silico design only; confirm experimentally.")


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
            st.error(f"Could not fetch '{name}'. Paste a sequence instead."); st.stop()
        st.success(f"Fetched {label}: {name} ({len(seq)} nt)")
        return seq
    return text


with st.sidebar:
    st.header("Input A - trigger")
    tA_name = st.text_input("Trigger gene name (auto-fetch)", placeholder="e.g. KRAS, MYC")
    tA_seq = st.text_area("…or trigger sequence", height=80, placeholder="ACGU…")
    st.divider()
    st.header("Input B - target")
    tB_name = st.text_input("Target gene name (auto-fetch)", placeholder="e.g. PLK1, KIF11")
    tB_seq = st.text_area("…or target / 3'UTR sequence", height=80, placeholder="ACGU…")
    st.divider()
    reco = st.slider("Recognition window (nt)", 10, 24, 16)
    go = st.button("Design device", type="primary")
    st.divider()
    st.caption("© 2026 Epigenuity LLC · MIT License")

if go:
    with st.spinner("Resolving sequences…"):
        trig = resolve(tA_seq, tA_name, "trigger")
        targ = resolve(tB_seq, tB_name, "target")
    if not trig or not targ:
        st.error("Provide both a trigger and a target (name or sequence)."); st.stop()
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
    st.write("Enter a **trigger** (input A) and a **target** (input B) in the sidebar - by gene name or "
             "sequence - and click **Design device**. The tool returns an RNA-only AND-gate device, its "
             "predicted OFF/ON states, trigger-dependent activation energy, single-nucleotide "
             "discrimination, and the 2x2 truth table.")

st.divider()
st.caption("Conditional Decay Logic Designer · Developed by **Ravi Goyal, MD, PhD, Epigenuity LLC** "
           "(Tucson, AZ) · © 2026 Epigenuity LLC · MIT License")
