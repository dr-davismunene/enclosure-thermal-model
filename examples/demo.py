"""Produce docs/enclosure_demo.png: temperature field and peak temperature against cooling."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from enclosure import Enclosure, solve_steady

amb = {"left": 30.0, "right": 30.0, "bottom": 30.0, "top": 30.0}
box = (0.08, 0.16, 0.04, 0.08)
h_natural = {"left": 8, "right": 8, "bottom": 4, "top": 12}
base = Enclosure(0.30, 0.20, 2.0, h_natural, amb, source_power=200.0, source_box=box)
r = solve_steady(base, 90, 60)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
im = ax1.imshow(r["T"], origin="lower", extent=[0, 300, 0, 200], cmap="inferno")
ax1.add_patch(plt.Rectangle((box[0] * 1e3, box[2] * 1e3), (box[1] - box[0]) * 1e3, (box[3] - box[2]) * 1e3,
                            fill=False, ec="white", ls="--", lw=1))
fig.colorbar(im, ax=ax1, label="T (°C)")
ax1.set(xlabel="x (mm)", ylabel="y (mm)", title=f"Natural convection: peak {r['T_max']:.1f} °C")
hs = np.array([4, 6, 8, 12, 16, 25, 35, 50.0])
peaks = []
for h in hs:
    enc = Enclosure(0.30, 0.20, 2.0, {s: h for s in amb}, amb, source_power=200.0, source_box=box)
    peaks.append(solve_steady(enc, 60, 40)["T_max"])
ax2.plot(hs, peaks, "o-", color="#2f5fb3")
ax2.axvspan(2, 15, color="#9aa3b2", alpha=0.2, label="typical natural convection")
ax2.axvspan(15, 55, color="#2f5fb3", alpha=0.08, label="typical forced air")
ax2.axhline(85, color="#d1772e", ls="--", lw=1, label="example component limit 85 °C")
ax2.set(xlim=(2, 55), xlabel="h on all faces (W/m²K)", ylabel="peak temperature (°C)")
ax2.set_title("Cooling options, 200 W per metre depth")
ax2.legend(fontsize=8)
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "enclosure_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
