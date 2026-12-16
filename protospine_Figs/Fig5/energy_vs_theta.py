"""Dome energy vs theta at fixed N (Fig 5 parameters: v2 with khat 40, kagg -60,
mu0 -4.5), minimised over phi (high branch) and rp at each theta, as the
driver's shape optimiser does. Saves a figure and prints the terms."""
import os, sys, numpy as np
sys.path.insert(0, "/home/bhalla/homework/Vinu/CODE/proto_spines")
from scipy.optimize import minimize
import protospine_2nd_order.energy as E
P = E.PAPER_PARAMS["v2"].with_(khat_kT=40.0, k_agg=-60.0, mu0_kcal=-4.5)
CONC = 5e-4          # mM (0.5 uM); the partition term does not depend on shape
lo, hi = E.HIGH_PHI
def best(N, th, P=P):
    def f(u):
        phi, rp = u
        rm = np.sqrt(N / (phi * P.phisat) / (2 * np.pi * (1 - np.cos(th))))
        al = rm * th * 1e6
        pen = 1e6 * max(E.ALEN_BOUNDS_UM[0] - al, 0, al - E.ALEN_BOUNDS_UM[1]) ** 2
        e = E.total_energy_kT(P, rm, th, rp * 1e-6, N, CONC)
        return e + pen if np.isfinite(e) else 1e30
    r = min((minimize(f, [p0, r0], method="L-BFGS-B", bounds=[(max(lo, 1e-6), min(hi, 1 - 1e-9)), E.RP_BOUNDS_UM])
             for p0 in (0.3, 0.6, 0.9) for r0 in (0.05, 0.3, 1.0)), key=lambda r: r.fun)
    phi, rp = r.x
    rm = np.sqrt(N / (phi * P.phisat) / (2 * np.pi * (1 - np.cos(th))))
    return r.fun, rm, rp * 1e-6, phi
TH = np.concatenate([np.linspace(0.01, 0.1, 19), np.linspace(0.12, 1.2, 37)])
if __name__ == "__main__":
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    NS = [100, 250, 400, 500, 600, 800, 1000, 1500, 2000]
    out = {}
    for N in NS:
        e = np.array([best(N, th)[0] for th in TH]); out[N] = e
        k = np.argmin(e)
        rm, rp, phi = best(N, TH[k])[1:]
        t = {n: v / P.KBT for n, v in E.energy_terms(P, rm, TH[k], rp, N, CONC).items()}
        print(f"N {N:5d}: theta* {TH[k]:.3f}  E(theta*)-E(0.01) {e[k]-e[0]:8.2f} kT   slope at floor {(e[1]-e[0])/(TH[1]-TH[0]):8.1f} kT/rad"
              f"   phi {phi:.2f} rp {rp*1e9:.0f} nm r_base {rm*np.sin(TH[k])*1e9:.0f} nm")
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs", "energy_vs_theta.npy"), np.column_stack([TH] + [out[N] for N in NS]))
    fig, ax = plt.subplots(figsize=(8, 5))
    cm = matplotlib.colormaps["cividis"]
    for i, N in enumerate(NS):
        ax.plot(TH, out[N] - out[N][0], color=cm(i / (len(NS) - 1)), lw=2, label=f"N = {N}")
        k = np.argmin(out[N]); ax.plot(TH[k], out[N][k] - out[N][0], "o", color=cm(i / (len(NS) - 1)), ms=6)
    ax.axhline(0, color="#666666", lw=0.8); ax.set_xlabel("θ (rad)"); ax.set_ylabel("E(θ) − E(θ = 0.01)  (kT)")
    ax.set_ylim(-90, 40); ax.set_xlim(0, 1.2)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=8, ncol=1, loc="center left", bbox_to_anchor=(1, 0.5))
    ax.set_title("Dome energy vs θ at fixed N, minimised over φ and saddle radius (Fig 5 parameters)", fontsize=9, loc="left")
    fig.savefig("/home/bhalla/homework/Vinu/CODE/proto_spines/protospine_Figs/Fig5/figs/energy_vs_theta.png", dpi=150, bbox_inches="tight")
