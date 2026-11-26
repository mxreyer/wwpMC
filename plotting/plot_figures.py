#!/usr/bin/env python3
"""Plot the wwpMC figures of the paper from the CSV data written by the Mathematica scripts.

  traj    |M_1|^2/|M_sub|^2 on PS trajectories (Figs. 1 and 5), data from
          trajectories/<proc>_trajectories.m in data/<proc>_trajectories_{collinear,soft}/
  clouds  |M_1|^2/|M_sub|^2 of single MC points after the integration (Fig. 3 and wwpMC
          panels of Fig. 6), data from the event generation of integration/integrate_<proc>_RS.m
          with 10^6 integration points in data/<proc>_clouds_{wBoson,fermion}_1M/

Usage:
  python3 plotting/plot_figures.py traj   [--proc nunuWWP|PeWnuP] [--format pdf|png|pgf] [--usetex]
  python3 plotting/plot_figures.py clouds [--proc nunuWWP|PeWnuP] [--format pdf|png|pgf] [--usetex]
Plots are written to plotting/plots/<proc>/.
"""
import argparse
import os
import re

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mticker  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
WCOL, FCOL, LCOL = 'C3', 'C0', '0.5'
DASHES = [(0, (2, 1)), (0, (3, 1.5)), (0, (4, 2)), (0, (5, 2.5))]

PROCLABEL = {
    'nunuWWP': (r'$\nu_\mathrm{e}\bar\nu_\mathrm{e} \to \mathrm{W}^+ \mathrm{W}^- \gamma$',
                r'$\theta_{\gamma \nu_\mathrm{e}}= 4 \pi / 5,\, \phi_{\gamma \nu_\mathrm{e}}=5 \pi/3,\,'
                r' \beta_{\mathrm{W}^- \gamma}= \pi / 3$'),
    'PeWnuP': (r'$\gamma \mathrm{e}^- \to \mathrm{W}^- \nu_\mathrm{e} \gamma$',
               r'$\theta_{\gamma \gamma}= 4 \pi / 5,\, \phi_{\gamma \gamma}=5 \pi/3,\,'
               r' \beta_{\mathrm{W}^- \gamma}= \pi / 3$'),
}
FERMCITE = r' \cite{dittmaier1999photonrad}'


def tex(s, usetex):
    """Strip LaTeX-only constructs if matplotlib's mathtext is used."""
    if usetex:
        return s
    s = re.sub(r'\\cite\{[^}]*\}', '', s)
    s = re.sub(r'\\textsc\{([^}]*)\}', r'\1', s)
    return s


def readcsv(path):
    """Read a one-column (or one-row) CSV written by Mathematica's Export."""
    vals = []
    with open(path) as f:
        for line in f:
            for tok in line.strip().split(','):
                tok = tok.strip().strip('"')
                if not tok:
                    continue
                tok = tok.replace('*^', 'e')
                try:
                    vals.append(float(tok))
                except ValueError:  # e.g. ComplexInfinity
                    vals.append(np.nan)
    return np.array(vals)


def save(fig, proc, name, fmt):
    outdir = os.path.join(HERE, 'plots', proc)
    os.makedirs(outdir, exist_ok=True)
    fn = os.path.join(outdir, f'{name}.{fmt}')
    fig.savefig(fn, dpi=500)
    plt.close(fig)
    print('wrote', fn)


def shifted_lines(ax, x, ys_f, ys_w, dist=1):
    """Fermion lines shifted upwards, W-boson lines downwards (as in the paper)."""
    n = len(ys_f)
    for k in range(1, n + 1):
        ax.axhline(y=1 + k * dist, color=LCOL, ls=':', lw=1.5)
        ax.axhline(y=1 - k * dist, color=LCOL, ls=':', lw=1.5)
    for k, (yf, yw) in enumerate(zip(ys_f, ys_w)):
        sf, sw = (n - k) * dist, (k + 1) * dist
        ax.semilogx(x if np.ndim(x) == 1 else x[k], yf + sf, c=FCOL, ls=DASHES[k], lw=2)
        ax.semilogx(x if np.ndim(x) == 1 else x[k], yw - sw, c=WCOL, ls=DASHES[k], lw=2)
        xx = x if np.ndim(x) == 1 else x[k]
        i = len(xx) // 2
        ax.annotate(f'(shifted by +{sf})', xy=(xx[i], yf[i] + sf), xytext=(xx[i], yf[i] + sf + .3 * dist), c=FCOL)
        ax.annotate(f'(shifted by -{sw})', xy=(xx[i], yw[i] - sw), xytext=(xx[i], yw[i] - sw - .6 * dist), c=WCOL)
    return n


def plot_traj(proc, fmt, usetex):
    procl, parl = PROCLABEL[proc]
    head = procl + r', $\sqrt{s}=100\,\mathrm{TeV}$, \textsc{wwpMC}' + '\n' + parl
    collines = [Line2D([0], [0], color=FCOL, lw=2, label=tex('fermion dipoles' + FERMCITE, usetex)),
                Line2D([0], [0], color=WCOL, lw=2, label='W-boson dipoles')]

    # collinear trajectories
    d = os.path.join(HERE, 'data', f'{proc}_trajectories_collinear')
    thetas = readcsv(os.path.join(d, 'alpha.csv'))
    ys_w = [readcsv(os.path.join(d, f'ros-wBoson-{k}.csv')) for k in range(1, 5)]
    ys_f = [readcsv(os.path.join(d, f'ros-fermion-{k}.csv')) for k in range(1, 5)]
    fig, ax = plt.subplots()
    shifted_lines(ax, thetas, ys_f, ys_w)
    egam = [20000, 10000, 2000, 100]  # sqrt(s)/{5,10,50,1000}
    patlines = [Line2D([0], [0], color='k', ls=DASHES[k], lw=2,
                       label=rf'$E_\gamma={e}\,\mathrm{{GeV}}$') for k, e in enumerate(egam)]
    ax.legend(handles=collines + patlines, bbox_to_anchor=(0, 1.02, 1, 0.2), loc='lower left',
              mode='expand', borderaxespad=0, ncol=3, handlelength=2.9)
    ax.text(0.97, 0.97, tex(head, usetex), transform=ax.transAxes, ha='right', va='top', linespacing=1.5)
    ax.annotate('collinear limit', c=LCOL, va='center', xy=(thetas[0], 1), xytext=(thetas[0] * 10, 1),
                arrowprops=dict(arrowstyle='->', color=LCOL))
    ax.set_xlabel(r'polar angle $\alpha_{\mathrm{W}^- \gamma}$ between $\mathrm{W}^-$ and photon')
    ax.set_ylabel(r'ratio $|\mathcal{M}_1|^2/|\mathcal{M}_\mathrm{(sub)}|^2$ on PS trajectories')
    ax.set_ylim(-4.2, 8.2)
    ax.yaxis.set_major_locator(mticker.MultipleLocator(1))
    fig.tight_layout()
    save(fig, proc, 'diptraj-coll', fmt)

    # soft trajectories
    d = os.path.join(HERE, 'data', f'{proc}_trajectories_soft')
    pjs = readcsv(os.path.join(d, 'k0.csv'))
    ys_w = [readcsv(os.path.join(d, f'ros-wBoson-{k}.csv')) for k in range(1, 4)]
    ys_f = [readcsv(os.path.join(d, f'ros-fermion-{k}.csv')) for k in range(1, 4)]
    fig, ax = plt.subplots()
    shifted_lines(ax, pjs, ys_f, ys_w)
    patlines = [Line2D([0], [0], color='k', ls=DASHES[k], lw=2,
                       label=rf'$\alpha_{{\mathrm{{W}}^- \gamma}}={a}$')
                for k, a in enumerate([r'\pi/10', r'\pi/3', r'\pi/2'])]
    ax.legend(handles=collines + patlines, bbox_to_anchor=(0, 1.02, 1, 0.2), loc='lower left',
              mode='expand', borderaxespad=0, ncol=3, handlelength=2.9)
    ax.text(0.03, 0.97, tex(head, usetex), transform=ax.transAxes, ha='left', va='top', linespacing=1.5)
    ax.annotate('soft limit', c=LCOL, va='center', xy=(pjs[0], 1), xytext=(pjs[0] * 3, 1),
                arrowprops=dict(arrowstyle='->', color=LCOL))
    ax.set_xlabel(r'photon energy $k^0\,[\mathrm{GeV}]$')
    ax.set_ylabel(r'ratio $|\mathcal{M}_1|^2/|\mathcal{M}_\mathrm{(sub)}|^2$ on PS trajectories')
    ax.set_ylim(-3.2, 6.2)
    ax.yaxis.set_major_locator(mticker.MultipleLocator(1))
    fig.tight_layout()
    save(fig, proc, 'diptraj-pjs-soft', fmt)


def plot_clouds(proc, fmt, usetex, npoint_target=50000):
    dipnrs = [1, 2] if proc == 'nunuWWP' else [1]
    for dtype in ['wBoson', 'fermion']:
        d = os.path.join(HERE, 'data', f'{proc}_clouds_{dtype}_1M')
        if not os.path.isdir(d):
            print('missing', d)
            continue
        ros = readcsv(os.path.join(d, 'ros.csv'))
        r = readcsv(os.path.join(d, 'real.csv'))
        s = readcsv(os.path.join(d, 'dipoleSum.csv'))
        for nr in dipnrs:
            alphas = readcsv(os.path.join(d, f'alpha{nr}.csv'))
            softv = readcsv(os.path.join(d, f'softVar{nr}.csv'))
            thetas = readcsv(os.path.join(d, f'theta{nr}.csv'))
            # first (at most) npoint_target points; drop points with R=0 or S=0 (edge-of-PS effects)
            nmax = min(npoint_target, len(thetas))
            sl = slice(1, nmax)
            m = (r[sl] != 0) & (s[sl] != 0)
            # alphas: y_ij (FF) or 1-x_ia (FI); softv: z_j = 1-z_ij (FF) or 1-z_ia (FI)
            x0, x1, x2, y = alphas[sl][m], softv[sl][m], thetas[sl][m], ros[sl][m]
            if proc == 'nunuWWP':
                i, j = (r'\mathrm{W}^-', r'\mathrm{W}^+') if nr == 1 else (r'\mathrm{W}^+', r'\mathrm{W}^-')
                xl0 = rf'dipole variable $y_{{ij}}$ for $i={i}, j={j}$'
                xl1 = rf'dipole variable $1-z_{{ij}}$ for $i={i}, j={j}$'
                cut = r'$10^\circ \leq \theta_{\mathrm{W}^\pm \nu_\mathrm{e}} \leq 170^\circ$'
                kind = 'FF'
            else:
                i = r'\mathrm{W}^-'
                xl0 = r'dipole variable $1-x_{ia}$ for $i=\mathrm{W}^-, a=\mathrm{e}^-$'
                xl1 = r'dipole variable $1-z_{ia}$ for $i=\mathrm{W}^-, a=\mathrm{e}^-$'
                cut = r'$10^\circ \leq \theta_{\mathrm{W}^- \gamma} \leq 170^\circ$'
                kind = 'FI'
            col = WCOL if dtype == 'wBoson' else FCOL
            dipstr = 'W-boson' if dtype == 'wBoson' else 'fermion'
            fig, ax = plt.subplots(3, 1, figsize=(6.4, 7))
            for a, x in zip(ax, [x0, x1, x2]):
                a.axhline(1, color='0.7', lw=1.5)
                a.loglog(x, y, ms=1, ls='None', marker='.', c=col, rasterized=True)
                a.set_ylim(0.05, 500)
                a.set_ylabel(r'$|\mathcal{M}_1|^2/|\mathcal{M}_\mathrm{(sub)}|^2$')
            ax[0].set_xlim(5e-10, 1)
            ax[1].set_xlim(5e-10, 1)
            ax[2].set_xlim(5e-4, 1)
            ax[0].set_xlabel(xl0)
            ax[1].set_xlabel(xl1)
            ax[2].set_xlabel(rf'polar angle $\alpha_{{{i} \gamma}}$ between ${i}$ and photon')
            ax[0].set_title(r'$|\mathcal{M}_1|^2/|\mathcal{M}_\mathrm{(sub)}|^2$ in MC integration of '
                            r'$|\mathcal{M}_1|^2-|\mathcal{M}_\mathrm{(sub)}|^2$', pad=18)
            ax[0].text(0.03, 0.9, tex(r'\textsc{wwpMC} integration,' + '\n' + f' {dipstr} {kind} dipoles'
                                      + (FERMCITE if dtype == 'fermion' else ''), usetex),
                       ha='left', va='top', transform=ax[0].transAxes, linespacing=1.5)
            ax[1].text(0.03, 0.9, PROCLABEL[proc][0] + r', $\sqrt{s}=100\,\mathrm{TeV}$,' + '\n' + cut,
                       ha='left', va='top', transform=ax[1].transAxes, linespacing=1.5)
            for a, lab in zip(ax, ['soft or collinear limit', 'soft limit', 'collinear limit']):
                a.annotate(lab, c='0.7', va='center', xy=(0.03, 0.15), xycoords=a.transAxes,
                           xytext=(0.15, 0.15), textcoords=a.transAxes,
                           arrowprops=dict(arrowstyle='->', color='0.7'))
            fig.tight_layout()
            save(fig, proc, f'ros-int-wwpMC-{nr}-{dtype}', fmt)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('what', choices=['traj', 'clouds'])
    ap.add_argument('--proc', choices=['nunuWWP', 'PeWnuP'], nargs='*', default=['nunuWWP', 'PeWnuP'])
    ap.add_argument('--format', default='pdf', choices=['pdf', 'png', 'pgf'])
    ap.add_argument('--usetex', action='store_true', help='typeset labels with LaTeX (as in the paper)')
    args = ap.parse_args()
    plt.rcParams['text.usetex'] = args.usetex
    for proc in args.proc:
        if args.what == 'traj':
            plot_traj(proc, args.format, args.usetex)
        else:
            plot_clouds(proc, args.format, args.usetex)


if __name__ == '__main__':
    main()
