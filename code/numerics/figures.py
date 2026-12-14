"""Draw Figures 1 and 2 of the paper and write the plotted values to CSV.

Figure 1(b) uses the exact reduction of Lemma 1: for a rule that depends on the
reports only through the product of their odds, the worst regret at prior p over
conditionally independent experiments is the concave envelope at p of
g(b) = (F(odds(p)*odds(b)) - b)^2.  The envelope is evaluated on a grid, so the
curves are numerical illustrations (lower estimates of each supremum), not proofs.
Figure 2 plots the certified finite bounds of Table 4 (from verify_finite.py)
together with the asymptotic formula.
Requires numpy and matplotlib.  Run from this folder: python3 -B figures.py
"""
import sys as _sys
if _sys.flags.optimize:
    raise SystemExit("Run without -O: the assertions in this script carry the checks.")
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "svg.hashsalt": "fig",
                            "path.simplify": False})
OUT = Path(__file__).resolve().parents[2] / "figures"
OUT.mkdir(exist_ok=True)
K = (5 * 5 ** 0.5 - 11) / 8
PSTAR = (3 - 5 ** 0.5) / 4


def F(r):
    return r * (r + 3) / (r * r + 6 * r + 1)


def product_rules():
    return {
        "F (Theorem 2)": F,
        "geometric odds": lambda r: np.sqrt(r) / (1 + np.sqrt(r)),
        "logit weight 0.5168": lambda r: r ** 0.5168 / (1 + r ** 0.5168),
    }


def envelope_worst(rule, p, b):
    t = p / (1 - p)
    with np.errstate(divide="ignore"):
        r = np.where(b < 1, t * b / np.where(b < 1, 1 - b, 1), np.inf)
    val = np.where(np.isinf(r), 1.0, rule(np.where(np.isinf(r), 1.0, r)))
    g = (val - b) ** 2
    lo, hi = b <= p, b >= p
    bl, gl, bh, gh = b[lo], g[lo], b[hi], g[hi]
    w = (bh[None, :] - p) / np.maximum(bh[None, :] - bl[:, None], 1e-300)
    v = np.where(bh[None, :] > bl[:, None], w * gl[:, None] + (1 - w) * gh[None, :], 0.0)
    return float(v.max())


def figure1():
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
    x = np.linspace(0.001, 0.999, 999)
    r = (x / (1 - x)) ** 2
    ax[0].plot(x, F(r), color="#1b5e7a", lw=1.6, label="F (minimax, any experts)")
    ax[0].plot(x, x, color="#b0503c", lw=1.2, ls="--", label="average-prior A and plain mean")
    ax[0].plot(x, r / (1 + r), color="#777777", lw=1.0, ls=":", label="Bayes with prior 1/2")
    ax[0].set_xlabel("both forecasters report x")
    ax[0].set_ylabel("combined forecast")
    ax[0].set_title("(a) Output when the two reports agree", fontsize=9)
    ax[0].legend(frameon=False, fontsize=7, loc="upper left")
    ps = np.linspace(0.005, 0.995, 199)
    b = np.unique(np.concatenate([np.linspace(0, 1, 1201), [1 - PSTAR, PSTAR]]))
    rows = []
    styles = {"F (Theorem 2)": ("#1b5e7a", "-"), "geometric odds": ("#b0503c", "--"),
              "logit weight 0.5168": ("#5a7d2a", "-.")}
    for name, rule in product_rules().items():
        ys = [envelope_worst(rule, p, b) for p in ps]
        rows.append((name, ys))
        ax[1].plot(ps, ys, color=styles[name][0], ls=styles[name][1], lw=1.3, label=name)
    ax[1].axhline(K, color="black", lw=0.6)
    ax[1].text(0.5, K + 0.0007, "K = 0.02254", ha="center", fontsize=7)
    ax[1].set_ylim(0, 0.03)
    ax[1].set_xlabel("hidden prior p")
    ax[1].set_ylabel("worst-case regret at this prior")
    ax[1].set_title("(b) Worst case over experiments, prior fixed", fontsize=9)
    ax[1].legend(frameon=False, fontsize=7, loc="lower center")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_two_experts.pdf", metadata={"CreationDate": None, "ModDate": None})
    with open(OUT / "fig1_values.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["prior"] + [n for n, _ in rows])
        for i, p in enumerate(ps):
            w.writerow([f"{p:.4f}"] + [f"{ys[i]:.6g}" for _, ys in rows])
    peak = max(rows[0][1])
    assert peak <= K + 1e-12, peak
    print("Figure 1: max over priors of the F curve %.6f (K = %.6f); geometric %.6f; logit %.6f"
          % (peak, K, max(rows[1][1]), max(rows[2][1])))


def figure2():
    # certified rows (n, lower, upper identical, upper heterogeneous) from verify_finite.py, in millionths
    cert = [(3, 23104, 111112, 111112), (5, 46840, 145589, 160000), (10, 85979, 178817, 202500),
            (25, 138784, 211013, 230400), (100, 199233, 236361, 240000), (1000, 240466, 248031, 249002),
            (10000, 248601, 249745, 249901)]
    n = np.array([c[0] for c in cert], dtype=float)
    lo = np.array([c[1] for c in cert]) / 1e6
    ui = np.array([c[2] for c in cert]) / 1e6
    uc = np.array([c[3] for c in cert]) / 1e6
    fig, ax = plt.subplots(figsize=(4.6, 2.9))
    ax.fill_between(n, lo, ui, color="#1b5e7a", alpha=0.18, lw=0, label="certified range, identical experts")
    ax.plot(n, lo, "o-", color="#1b5e7a", ms=3, lw=1.1, label="certified lower bound (both classes)")
    ax.plot(n, uc, "s--", color="#b0503c", ms=3, lw=1.0, label="certified upper bound, unequal experts")
    nn = np.logspace(np.log10(3), 4, 200)
    asym = 0.25 - (2 * np.log(nn) - np.log(np.log(nn)) + 2 + np.log(np.pi / 256)) / nn
    ax.plot(nn, asym, color="#777777", lw=0.9, ls=":", label="two-term asymptotic formula")
    ax.axhline(0.25, color="black", lw=0.6)
    ax.axhline(K, color="black", lw=0.6, ls="--")
    ax.text(3.2, 0.252, "1/4: always forecast 50%", fontsize=7)
    ax.text(3.2, K + 0.004, "two experts: K", fontsize=7)
    ax.set_xscale("log")
    ax.set_ylim(0, 0.27)
    ax.set_xlabel("number of forecasters n")
    ax.set_ylabel("minimax regret")
    ax.legend(frameon=False, fontsize=6.5, loc="lower right", bbox_to_anchor=(1.0, 0.12))
    fig.tight_layout()
    fig.savefig(OUT / "fig2_panels.pdf", metadata={"CreationDate": None, "ModDate": None})
    print("Figure 2 written from %d certified rows" % len(cert))


if __name__ == "__main__":
    figure1()
    figure2()
