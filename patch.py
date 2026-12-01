"""
4x2 Butler matrix + Wilkinson patch array: radiation patterns at
5.925 GHz (lower band edge), 6.175 GHz (centre) and 6.585 GHz (upper band edge).

Total pattern = HFSS single-patch pattern x Annex A array factor.
Folder layout (relative to this file):
    data/2D_Gain_LowerboundF.csv   HFSS pattern at 5.925 GHz
    data/2D_Gain_centreF.csv       HFSS pattern at 6.175 GHz
    data/2D_Gain_UpperboundF.csv   HFSS pattern at 6.585 GHz
    asset/                         figures are saved here

Assumption: Butler phases fixed at centre-frequency values
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
ASSET = HERE / "asset"
ASSET.mkdir(exist_ok=True)

# ---------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------
c = 3e8
f0 = 6.175e9                 # design frequency
d = c / f0 / 2               # element spacing, fixed at lambda0/2 at f0 (~24.3 mm)
N = 4                        # antenna columns
n = np.arange(N).reshape(-1, 1)

phi_deg = np.linspace(-90, 90, 1801)
phi_rad = np.deg2rad(phi_deg)

# Ideal progressive phase per input port (Table 2 of the brief)
IDEAL_ALPHA = {"Port 1": -45, "Port 2": 135, "Port 3": -135, "Port 4": 45}

# Default loss per patch: Butler split (-6.3 dB) + Wilkinson split (-3.05 dB)
DEFAULT_LOSS_DB = -9.35

# ---------------------------------------------------------------------
# Data for each frequency
#   phases: AWR Ang(S(m,x)) in physical column order  port 7, 5, 8, 6
#   mags_db (optional): AWR DB(|S(m,x)|) in the same order. Leave as None
#                       to use DEFAULT_LOSS_DB for every path.
# ---------------------------------------------------------------------
FREQ_DATA = {
    5.925e9: {
        "name": "Lower band edge",
        "csv": "2D_Gain_LowerboundF.csv",
        "phases": {  
            "Port 1": [137.60,  92.50,  47.45,  -0.09],
            "Port 2": [-132.50, -0.01, 137.40, -87.27],
            "Port 3": [-87.27, 137.60,  -0.09, -132.50],
            "Port 4": [-0.09,   47.73,  92.34, 137.60],
        },
        "mags_db": None,
    },
    6.175e9: {
        "name": "Centre frequency",
        "csv": "2D_Gain_centreF.csv",
        "phases": {
            "Port 1": [137.60,  92.50,  47.45,  -0.09],
            "Port 2": [-132.50, -0.01, 137.40, -87.27],
            "Port 3": [-87.27, 137.60,  -0.09, -132.50],
            "Port 4": [-0.09,   47.73,  92.34, 137.60],
        },
        "mags_db": None,
    },
    6.585e9: {
        "name": "Upper band edge",
        "csv": "2D_Gain_UpperboundF.csv",
        "phases": { 
            "Port 1": [137.60,  92.50,  47.45,  -0.09],
            "Port 2": [-132.50, -0.01, 137.40, -87.27],
            "Port 3": [-87.27, 137.60,  -0.09, -132.50],
            "Port 4": [-0.09,   47.73,  92.34, 137.60],
        },
        "mags_db": None,
    },
}


# ---------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------
def load_patch_pattern(csv_path):
    """Load an HFSS 2D gain export and return the linear field pattern on phi_deg."""
    df = pd.read_csv(csv_path)
    print(f"  {csv_path.name}: columns {list(df.columns)}")

    theta_col = [col for col in df.columns if "theta" in col.lower()][0]
    gain_col = [col for col in df.columns if "gain" in col.lower()][0]

    # If several frequencies were exported in one file, keep the first only
    freq_cols = [col for col in df.columns if "freq" in col.lower()]
    if freq_cols and df[freq_cols[0]].nunique() > 1:
        print(f"  WARNING: several frequencies in {csv_path.name}; using the first one")
        df = df[df[freq_cols[0]] == df[freq_cols[0]].iloc[0]]

    # Keep only the first Phi cut (Phi = 0 deg, H-plane)
    phi_cols = [col for col in df.columns if "phi" in col.lower()]
    if phi_cols:
        df = df[df[phi_cols[0]] == df[phi_cols[0]].iloc[0]]

    theta = df[theta_col].values.astype(float)
    gain = df[gain_col].values.astype(float)
    theta = ((theta + 180) % 360) - 180          # [0, 360] -> [-180, 180]
    idx = np.argsort(theta)
    gain_db = np.interp(phi_deg, theta[idx], gain[idx])
    print(f"  Patch broadside gain: {np.interp(0, theta[idx], gain[idx]):.2f} dBi")
    return 10 ** (gain_db / 20.0)


def ideal_angle(alpha_deg, f):
    """Ideal beam angle from sin(phi) = -alpha / (k d)."""
    kd = 2 * np.pi * f / c * d
    return np.degrees(np.arcsin(-np.deg2rad(alpha_deg) / kd))


def compute_beams(f, data, elem_field):
    """Return {port: (total_gain_db, af_only_db)} for one frequency."""
    kd = 2 * np.pi * f / c * d
    beams = {}
    for port, phases in data["phases"].items():
        if data["mags_db"] is None:
            amp = np.full(N, 10 ** (DEFAULT_LOSS_DB / 20.0))
        else:
            # AWR |S| (Butler) plus the Wilkinson split
            amp = 10 ** ((np.array(data["mags_db"][port]) - 3.05) / 20.0)
        col_amp = 2 * amp                         # two patches per column, in phase
        w = (col_amp * np.exp(1j * np.deg2rad(phases))).reshape(-1, 1)
        array_sum = np.abs(np.sum(w * np.exp(1j * n * kd * np.sin(phi_rad)), axis=0))
        total_db = 20 * np.log10(array_sum * elem_field + 1e-12)
        af_db = 20 * np.log10(array_sum * elem_field.max() + 1e-12)
        beams[port] = (total_db, af_db)
    return beams


def report(f, beams):
    """Print peaks, crossovers and sidelobes for one frequency."""
    print(f"\n  {'Port':<7}{'Ideal':>9}{'AF only':>10}{'With patch':>12}{'Peak gain':>12}")
    for port, (tot, af) in beams.items():
        print(f"  {port:<7}{ideal_angle(IDEAL_ALPHA[port], f):>+8.1f}°"
              f"{phi_deg[np.argmax(af)]:>+9.1f}°{phi_deg[np.argmax(tot)]:>+11.1f}°"
              f"{tot.max():>9.2f} dBi")

    print("  Crossovers:")
    for a, b in [("Port 1", "Port 4"), ("Port 1", "Port 3"), ("Port 4", "Port 2")]:
        ca, cb = beams[a][0], beams[b][0]
        lo, hi = sorted([np.argmax(ca), np.argmax(cb)])
        if hi - lo < 2:
            continue
        i = lo + np.argmin(np.abs(ca[lo:hi] - cb[lo:hi]))
        print(f"    {a}/{b} at {phi_deg[i]:+.1f}°: {ca.max() - ca[i]:.2f} dB below {a} peak, "
              f"{cb.max() - cb[i]:.2f} dB below {b} peak")

    print("  Largest sidelobes:")
    for port, (tot, _) in beams.items():
        pk = np.argmax(tot)
        humps = np.where((tot[1:-1] > tot[:-2]) & (tot[1:-1] > tot[2:]))[0] + 1
        humps = humps[humps != pk]
        if len(humps) == 0:
            continue
        sl = humps[np.argmax(tot[humps])]
        print(f"    {port}: {tot[sl]:.2f} dBi at {phi_deg[sl]:+.1f}° "
              f"-> {tot[pk] - tot[sl]:.2f} dB below main beam")


def plot_beams(ax, f, beams, title):
    for port, (tot, af) in beams.items():
        pk = np.argmax(tot)
        target = ideal_angle(IDEAL_ALPHA[port], f)
        line, = ax.plot(phi_deg, tot, linewidth=2,
                        label=f"{port} (ideal {target:+.1f}°, peak {phi_deg[pk]:+.1f}°)")
        ax.plot(phi_deg, af, "--", linewidth=1.2, color=line.get_color())
    ax.plot([], [], "k--", label="Array factor only (no patch pattern)")
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("Azimuth Angle φ from Broadside (Degrees)")
    ax.set_xlim([-90, 90])
    ax.set_ylim([-12, 18])
    ax.grid(True, linestyle="--", alpha=0.6)


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------
print(f"Fixed element spacing d = {d * 1e3:.2f} mm (lambda0/2 at {f0 / 1e9:.3f} GHz)")

results = {}
for f, data in FREQ_DATA.items():
    print(f"\n=== {data['name']}: {f / 1e9:.3f} GHz ===")
    if all(p == 0 for ph in data["phases"].values() for p in ph):
        print("  SKIPPED: AWR phases not filled in yet (still all zeros).")
        continue
    csv_path = DATA / data["csv"]
    if not csv_path.exists():
        print(f"  SKIPPED: {csv_path} not found.")
        continue

    elem_field = load_patch_pattern(csv_path)
    beams = compute_beams(f, data, elem_field)
    report(f, beams)
    results[f] = beams

    # One figure per frequency
    fig, ax = plt.subplots(figsize=(10, 5.5))
    plot_beams(ax, f, beams,
               f"4×2 Butler Matrix + Wilkinson Array Patterns at {f / 1e9:.3f} GHz "
               f"(d = {d * 1e3:.1f} mm)")
    ax.set_ylabel("Realized Array Gain (dBi)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=9)
    fig.tight_layout()
    fig.savefig(ASSET / f"Butler_Matrix_4x2_Beams_{f / 1e6:.0f}MHz.png",
                dpi=300, bbox_inches="tight")

# Side-by-side comparison of all frequencies that were computed
if len(results) > 1:
    fig, axes = plt.subplots(1, len(results), figsize=(6 * len(results), 5), sharey=True)
    for ax, (f, beams) in zip(np.atleast_1d(axes), results.items()):
        plot_beams(ax, f, beams, f"{FREQ_DATA[f]['name']}: {f / 1e9:.3f} GHz")
        ax.legend(fontsize=7, loc="lower center")
    np.atleast_1d(axes)[0].set_ylabel("Realized Array Gain (dBi)")
    fig.suptitle("Beam squint and gain variation across the band (real patch patterns)")
    fig.tight_layout()
    fig.savefig(ASSET / "Butler_Beam_Squint.png", dpi=300, bbox_inches="tight")

    # Summary table: beam angle and peak gain per port per frequency
    print("\n=== Summary: beam angle (peak gain) ===")
    print(f"  {'Port':<7}" + "".join(f"{f / 1e9:>20.3f} GHz" for f in results))
    for port in IDEAL_ALPHA:
        row = ""
        for beams in results.values():
            tot = beams[port][0]
            row += f"{phi_deg[np.argmax(tot)]:>+13.1f}° ({tot.max():5.1f} dBi)"
        print(f"  {port:<7}{row}")

plt.show()
