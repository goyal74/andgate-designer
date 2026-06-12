#!/usr/bin/env python3
"""
Conditional Decay Logic - RNA AND-gate device designer (Stage-1, in silico)
===========================================================================
Developed by Ravi Goyal, MD, PhD, Epigenuity LLC.

Input  : a trigger RNA (input A) and a target RNA / 3'UTR (input B).
Output : a designed single-stranded AND-gate device (sensing domain that the
         trigger COMPLETES into the ribozyme's critical stem + a hairpin-ribozyme
         core + a Staufen/STAU1-style decay adaptor complementary to the target),
         with ViennaRNA-predicted OFF vs ON states, a trigger-dependent activation
         energy, single-nucleotide discrimination, and the 2x2 truth table.

In-silico DESIGN + ON/OFF PREDICTION only (the sensing/ribozyme half). The decay
step is a Phase II wet-lab readout (precedented by Staufen-mediated decay:
Kim 2005; Gong & Maquat 2011). Not a medical device.
"""
import json, argparse
try:
    import RNA
except Exception:
    RNA = None

COMP = {"A": "U", "U": "A", "G": "C", "C": "G", "T": "A", "N": "N"}
CORE = "GGGAAACUCCCUUCGGGGAGUUUCCC"   # constant hairpin-ribozyme catalytic body (stand-in)
UPF1 = "GAAACAGG"                      # decay-triggering (UPF1/SMD-recruiting) module placeholder

def revcomp(s):
    s = s.upper().replace("T", "U")
    return "".join(COMP.get(b, "N") for b in reversed(s))

def clean(seq):
    return "".join(c for c in seq.upper().replace("T", "U") if c in "ACGU")

def accessible_window(seq, L=16, W=120):
    """Pick the most single-stranded window of length L (local folding)."""
    seq = clean(seq); n = len(seq)
    if n <= L:
        return 0, seq
    if RNA is None:
        return 0, seq[:L]
    Wl = min(W, n)
    pl = RNA.pfl_fold(seq, Wl, min(Wl, 100), 1e-4)
    paired = [0.0] * n
    for e in pl:
        try: i, j, p = e.i, e.j, e.p
        except AttributeError: i, j, p = e[0], e[1], e[2]
        paired[i-1] += p; paired[j-1] += p
    unp = [max(0.0, 1 - x) for x in paired]
    best_i, best = 0, -1
    for i in range(0, n - L + 1):
        s = sum(unp[i:i+L]) / L
        if s > best:
            best, best_i = s, i
    return best_i, seq[best_i:best_i+L]

def _bpp(seq):
    fc = RNA.fold_compound(seq); fc.pf(); return fc.bpp(), len(seq)

def design(trigger, target, reco=16, leader="UUUU"):
    trigger = clean(trigger); target = clean(target)
    _, twin = accessible_window(trigger, L=reco)        # recognition window on the trigger
    _, bwin = accessible_window(target, L=18)           # target 3'UTR window (input B)
    sensing = revcomp(twin)                             # completes the critical stem when trigger present
    adaptor = revcomp(bwin) + UPF1                      # STAU1-style duplex arm + decay module
    device  = leader + sensing + CORE + "AC" + adaptor
    s_lo = len(leader); s_hi = s_lo + len(sensing)

    res = {"trigger_window_5to3": twin, "target_window_5to3": bwin,
           "sensing_domain_5to3": sensing, "decay_adaptor_5to3": adaptor,
           "device_5to3": device, "device_len": len(device),
           "sensing_start": s_lo, "sensing_end": s_hi}

    if RNA is None:
        return res
    # OFF: device alone
    off_struct, off_mfe = RNA.fold(device)
    bpp, n = _bpp(device)
    paired = [0.0]*(n+1)
    for i in range(1, n+1):
        for j in range(i+1, n+1):
            paired[i] += bpp[i][j]; paired[j] += bpp[i][j]
    off_acc = sum(max(0.0, 1-paired[i]) for i in range(s_lo+1, s_hi+1))/len(sensing)
    # ON: device + trigger window (cofold)
    on_struct, on_dg = RNA.cofold(device + "&" + twin)
    # single-nt mismatch (central) discrimination
    mt = list(twin); k = len(mt)//2
    mt[k] = {"A":"C","C":"A","G":"U","U":"G"}.get(mt[k], "A"); mm = "".join(mt)
    _, mm_dg = RNA.cofold(device + "&" + mm)
    res.update({
        "off_structure": off_struct, "off_mfe": round(off_mfe, 1),
        "on_structure": on_struct, "on_dg": round(on_dg, 1),
        "mismatch_dg": round(mm_dg, 1),
        "sensing_off_accessibility": round(off_acc, 2),
        "activation_ddG_kcal": round(on_dg - off_mfe, 1),        # trigger-binding gain (more negative = stronger switch)
        "discrimination_ddG_kcal": round(mm_dg - on_dg, 1),      # >0 = mismatch destabilized (specificity)
        "truth_table": {
            "A_only (trigger, no target)": "device activates; adaptor released but finds no target -> no target decay",
            "B_only (target, no trigger)": "device stays OFF; adaptor not released -> no target decay",
            "A_AND_B": "device activates; released adaptor engages target 3'UTR -> conditional decay"},
    })
    return res

def main():
    ap = argparse.ArgumentParser(description="Conditional Decay Logic AND-gate designer")
    ap.add_argument("--trigger", required=True, help="trigger RNA (input A): sequence or .fa/.txt path")
    ap.add_argument("--target", required=True, help="target RNA / 3'UTR (input B): sequence or .fa/.txt path")
    ap.add_argument("--reco", type=int, default=16, help="recognition window length (nt)")
    ap.add_argument("--out", default="andgate.json")
    a = ap.parse_args()
    def load(x):
        import os
        if os.path.exists(x):
            t = open(x).read()
            return "".join(l for l in t.splitlines() if not l.startswith(">"))
        return x
    r = design(load(a.trigger), load(a.target), reco=a.reco)
    json.dump(r, open(a.out, "w"), indent=2)
    print("device:", r["device_5to3"])
    if "activation_ddG_kcal" in r:
        print("trigger-activation ΔΔG:", r["activation_ddG_kcal"], "kcal/mol | "
              "single-nt discrimination ΔΔG:", r["discrimination_ddG_kcal"], "kcal/mol | "
              "OFF sensing accessibility:", r["sensing_off_accessibility"])
    print("wrote", a.out)

if __name__ == "__main__":
    main()
