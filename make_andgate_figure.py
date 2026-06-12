#!/usr/bin/env python3
"""Render the AND-gate design: OFF structure + trigger-activation/discrimination logic."""
import json, sys
import RNA
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
NAVY,BLUE,RED,GREY,AMBER,TEAL="#1F3864","#2E6DB4","#C0504D","#BBBBBB","#E0922E","#2E9B8F"

def draw(jpath, out, title="Conditional Decay Logic - in-silico AND-gate design"):
    d=json.load(open(jpath))
    dev=d["device_5to3"]; s_lo=d["sensing_start"]; s_hi=d["sensing_end"]
    struct=d.get("off_structure") or RNA.fold(dev)[0]
    xy=RNA.simple_xy_coordinates(struct); xs=[c.X for c in xy]; ys=[c.Y for c in xy]
    pt=RNA.ptable(struct)
    fig=plt.figure(figsize=(11,5.2))
    ax=fig.add_axes([0.02,0.03,0.5,0.78])
    ax.plot(xs,ys,'-',color=GREY,lw=1.1,zorder=1)
    for i in range(1,len(pt)):
        j=pt[i]
        if j>i: ax.plot([xs[i-1],xs[j-1]],[ys[i-1],ys[j-1]],'-',color=BLUE,lw=.8,alpha=.5,zorder=1)
    for k,(x,y) in enumerate(zip(xs,ys)):
        hl=s_lo<=k<s_hi
        ax.scatter([x],[y],s=46 if hl else 20,c=(RED if hl else 'white'),
                   edgecolors=(RED if hl else '#999'),linewidths=1.0,zorder=3 if hl else 2)
    ax.set_aspect('equal'); ax.axis('off')
    ax.set_title("OFF state (no trigger): sensing domain accessible (red)",fontsize=10,color=NAVY,pad=4)

    ax2=fig.add_axes([0.58,0.50,0.40,0.40])
    labels=["device\nalone (OFF)","+ trigger\n(ON)","+ 1-nt\nmismatch"]
    vals=[d["off_mfe"], d["on_dg"], d["mismatch_dg"]]
    cols=[GREY,TEAL,AMBER]
    bars=ax2.bar(labels,vals,color=cols,width=.6)
    ax2.set_ylabel("free energy (kcal/mol)",fontsize=9,color=NAVY)
    ax2.axhline(0,color='#ccc',lw=.8)
    for b,v in zip(bars,vals):
        ax2.text(b.get_x()+b.get_width()/2, v-1.5, f"{v:.0f}",ha='center',va='top',fontsize=9)
    ax2.set_title(f"Trigger-dependent activation  ΔΔG = {d['activation_ddG_kcal']:.0f} kcal/mol\n"
                  f"Single-nt discrimination  ΔΔG = {d['discrimination_ddG_kcal']:.1f} kcal/mol",
                  fontsize=9.5,color=NAVY)
    ax2.tick_params(labelsize=8)

    ax3=fig.add_axes([0.58,0.05,0.40,0.34]); ax3.axis('off')
    tt=("AND-gate truth table (logic)\n"
        "  A only  (trigger, no target):  no target decay\n"
        "  B only  (target, no trigger):   no target decay\n"
        "  A AND B:                        conditional decay")
    ax3.text(0,0.95,tt,fontsize=9,va='top',family='monospace',color="#1A1A1A")
    ax3.text(0,0.10,f"sensing OFF-accessibility {d['sensing_off_accessibility']:.2f}  |  device {d['device_len']} nt",
             fontsize=8,color=GREY,va='top')
    fig.suptitle(title,fontsize=12,color=NAVY,fontweight='bold',y=1.05)
    fig.savefig(out,dpi=150,bbox_inches='tight'); plt.close(fig); print("wrote",out)

if __name__=="__main__":
    draw(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv)>3 else
         "Conditional Decay Logic - in-silico AND-gate design")
