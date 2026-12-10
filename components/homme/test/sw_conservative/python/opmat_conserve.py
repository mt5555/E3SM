#!/usr/bin/env python3
"""
Mass and tracer variance of the semi-discrete swtc1 solution p(t) = exp(A t) p0,
A = L - nu B (CG) or the DG transport operator L, as functions of time:

    mass      M(t) = sum_i m_i p_i(t)       = 1^T W p
    variance  V(t) = sum_i m_i p_i(t)^2     = p^T W p

with W = diag(m) the operator's own mass (assembled GLL mass for CG, each element's
spheremp for DG, as written to the .dofs files).  Plotted as relative changes
(M(t) - M0)/M0 and (V(t) - V0)/V0.  The Gaussian and the cosine bell of swtc1 have no
background, so V is (up to the tiny mean) the variance.  Also reported for each operator,
since they say what to expect:

    mass leak     ||A^T m|| ||p||/|M| scale: dM/dt = (A^T m)^T p, zero for a conservative A
    skewness      ||W A + A^T W|| / ||W A||: dV/dt = p^T (W A + A^T W) p
    actual l2 error of p(T) - p0 at whole revolutions (checks against opmat_shnorm.py)

p(t) on a uniform time grid comes from one scipy.sparse.linalg.expm_multiply call with
start/stop/num (both initial conditions as one block).

usage: opmat_conserve.py --mats DIR --out OUT --ne 15 [--nrev 1] [--per-rev 96]
                         [--velocity analytic|curlpsi] [--cases all | cg-f2-nu0 dg1-f0 ...]
                         [--jobs 6] [--replot]
cases: cg-f{2,0}-nu<nu30> (e.g. nu0, nu1e13; scaled as dx^nu_exp, default 3) and dg{0,1}-f{2,0}
(dg0 = central flux, dg1 = upwind flux).
"""
import argparse
import os
import time
from multiprocessing import Pool
import numpy as np
import scipy.sparse.linalg as spla
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from opmat_io import load
from opmat_eigs import name, omega, style_ax, INK, MUTED, GRID
from opmat_proj import gaussian
from opmat_shnorm import cosine_bell

FORM = {0: 'conservation', 2: 'split'}
ICS = ('Gaussian', 'cosine bell')
ALL = ['cg-f2-nu0', 'cg-f0-nu0', 'cg-f2-nu1e13', 'cg-f0-nu1e13', 'cg-f2-nu1e15', 'cg-f0-nu1e15',
       'dg0-f2', 'dg0-f0', 'dg1-f2', 'dg1-f0']
# color = method and dissipation; split form solid, conservation form with circles
COL = {'cg-nu0': '#eb6834', 'cg-nu1e13': '#c2185b', 'cg-nu1e14': '#6250d6', 'cg-nu1e15': '#7b3f00',
       'dg0': '#2a78d6', 'dg1': '#2a9d8f'}

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.grid': True,
                     'grid.color': GRID, 'grid.linewidth': 0.6, 'legend.frameon': False,
                     'figure.dpi': 130})


def parse(case):
    """'cg-f2-nu1e13' -> (method 'cg', form 2, nu30 1e13); 'dg1-f0' -> ('dg1', 0, 0)"""
    parts = case.split('-')
    nu30 = float(parts[2][2:]) if len(parts) > 2 else 0.0
    return parts[0], int(parts[1][1:]), nu30


def line_style(args, cases, case, lw):
    """split form: solid line; conservation form: thin line with hollow circles (two per revolution,
    offset per case so markers of coinciding curves do not overlap), drawn on top"""
    _, f, _ = parse(case)
    if f == 2:
        return dict(ls='-', lw=lw, zorder=2)
    step = max(1, args.per_rev // 2)
    off = (cases.index(case) * step // 8) % step
    return dict(ls='-', lw=0.8, marker='o', ms=4.5, mfc='none', mew=1.1, markevery=(off, step), zorder=3)


def color_key(case):
    m, _, nu30 = parse(case)
    return m if m != 'cg' else f'cg-nu{nu30:g}'.replace('+', '')


def label(case, ne, nu_exp):
    m, f, nu30 = parse(case)
    if m == 'cg':
        nu = nu30 * (30 / ne) ** nu_exp
        return f'CG {FORM[f]}, nu={nu:.2g}' if nu30 else f'CG {FORM[f]}, nu=0'
    return f'DG {FORM[f]}, {"central" if m == "dg0" else "upwind"} flux'


def vname(args, method):
    """matrix-file velocity part: 'analytic', 'analytic-dg0', 'curlpsi-dg1', ..."""
    return args.velocity if method == 'cg' else f'{args.velocity}-{method}'


def vtag(args):
    return '' if args.velocity == 'analytic' else f'-{args.velocity}'


def operator(args, case):
    m, f, nu30 = parse(case)
    nm = name(args.ne, args.sc, f, vname(args, m))
    d = load(os.path.join(args.mats, nm), ops=('L',))
    A = d['L']
    if nu30 > 0:
        B = load(os.path.join(args.mats, name(args.ne, 1, 2, 'analytic')), ops=('B',))['B']
        A = (A - nu30 * (30 / args.ne) ** args.nu_exp * B).tocsr()
    return nm, d, A


def run(args, case):
    nm, d, A = operator(args, case)
    m = d['mass']
    T = 2 * np.pi / omega(d['meta'])
    P0 = np.stack([gaussian(d['lat'], d['lon']), cosine_bell(d['lat'], d['lon'])], axis=1)
    K = args.nrev * args.per_rev
    t0 = time.time()
    P = spla.expm_multiply(A, P0, start=0.0, stop=args.nrev * T, num=K + 1, endpoint=True)
    tprop = time.time() - t0
    t = np.linspace(0.0, args.nrev * T, K + 1)
    M = np.einsum('i,kij->kj', m, P)                 # (K+1, 2)
    V = np.einsum('i,kij->kj', m, P ** 2)
    rev = np.arange(0, K + 1, args.per_rev)          # whole revolutions
    err = np.sqrt(np.einsum('i,kij->kj', m, (P[rev] - P0) ** 2) / V[0])
    pmax, pmin = P.max(axis=1), P.min(axis=1)        # (K+1, 2)
    # operator diagnostics
    c = A.T @ m                                      # dM/dt = c^T p
    WA = A.multiply(m[:, None]).tocsr()
    S = WA + WA.T
    skew = spla.norm(S) / spla.norm(WA)
    leak = np.abs(c @ P0) / np.abs(M[0])             # initial relative dM/dt, 1/s
    out = os.path.join(args.out, f'{nm}-{case}-rev{args.nrev}-conserve.npz')
    np.savez(out, t=t, T=T, M=M, V=V, err=err, rev=rev, pmax=pmax, pmin=pmin, n=d['n'],
             skew=skew, cnorm=np.linalg.norm(c) / np.linalg.norm(m), leak=leak, tprop=tprop)
    return case, out


def report(args, cases):
    lines = [f'NE{args.ne}, alpha=pi/4, {args.velocity} velocity, semi-discrete exp(At), {args.nrev} revolution(s)',
             'relative changes at the end; err = relative l2 error at the end (whole revolutions only)',
             f'{"case":34s} {"n":>6s} {"skew":>8s} {"|A^T m|/|m|":>11s} {"time":>6s}   '
             + '   '.join(f'{ic[:5]+" dM/M":>11s} {ic[:5]+" dV/V":>11s} {ic[:5]+" err":>10s}' for ic in ICS)]
    for case in cases:
        r = res(args, case)
        dm = (r['M'][-1] - r['M'][0]) / r['M'][0]
        dv = (r['V'][-1] - r['V'][0]) / r['V'][0]
        s = (f'{label(case, args.ne, args.nu_exp):34s} {int(r["n"]):6d} {float(r["skew"]):8.1e} '
             f'{float(r["cnorm"]):11.2e} {float(r["tprop"]):5.0f}s   ')
        s += '   '.join(f'{dm[j]:11.3e} {dv[j]:11.3e} {r["err"][-1, j]:10.3e}' for j in range(2))
        lines.append(s)
    txt = '\n'.join(lines)
    print(txt)
    with open(os.path.join(args.out, f'conserve_ne{args.ne}-sc{args.sc}{vtag(args)}-rev{args.nrev}.txt'), 'w') as fo:
        fo.write(txt + '\n')


def res(args, case):
    m, f, _ = parse(case)
    return np.load(os.path.join(args.out, f'{name(args.ne, args.sc, f, vname(args, m))}-{case}-rev{args.nrev}-conserve.npz'))


def plot(args, cases):
    """rows: mass, variance; columns: Gaussian, cosine bell.  Signed relative change on a
    symlog axis whose linear range is near roundoff, so conservative cases sit on zero."""
    fig, axs = plt.subplots(2, 2, figsize=(13, 8.2), sharex=True)
    for case in cases:
        r = res(args, case)
        days = r['t'] / 86400.0
        kw = dict(color=COL[color_key(case)], label=label(case, args.ne, args.nu_exp),
                  **line_style(args, cases, case, 1.5))
        for j in range(2):
            axs[0, j].plot(days, (r['M'][:, j] - r['M'][0, j]) / r['M'][0, j], **kw)
            axs[1, j].plot(days, (r['V'][:, j] - r['V'][0, j]) / r['V'][0, j], **kw)
    for j, ic in enumerate(ICS):
        style_ax(axs[0, j], f'{ic}: mass, (M(t) - M0) / M0')
        style_ax(axs[1, j], f'{ic}: variance, (V(t) - V0) / V0,  V = sum m p^2')
        for i in range(2):
            axs[i, j].set_yscale('symlog', linthresh=(args.linthresh_mass, args.linthresh)[i], linscale=0.5)
            axs[i, j].axhline(0, color=MUTED, lw=0.6)
        axs[1, j].set_xlabel('time (days)')
    axs[0, 0].set_xlim(0, days[-1])
    axs[0, 0].legend(fontsize=7, loc='best', ncol=2)
    fig.suptitle(f'NE{args.ne}, alpha=pi/4, {args.velocity} velocity: mass and variance of the semi-discrete '
                 f'solution exp(At) p0 (symlog)', color=INK, fontsize=10)
    fig.tight_layout()
    out = os.path.join(args.out, f'conserve_ne{args.ne}-sc{args.sc}{vtag(args)}-rev{args.nrev}.png')
    fig.savefig(out)
    plt.close(fig)
    print(out)


def plot_one(args, cases, j, q, linear=False):
    """one initial condition (j: 0 Gaussian, 1 cosine bell) and one quantity (q: 'V' variance or
    'M' mass) against time in revolutions; color = method, solid = split form, circles = conservation form.
    Variance on a symlog axis (linear=True: linear axis); mass, which stays at roundoff, on a linear axis"""
    fig, ax = plt.subplots(figsize=(11, 5.4))
    for case in cases:
        r = res(args, case)
        ax.plot(r['t'] / r['T'], (r[q][:, j] - r[q][0, j]) / r[q][0, j], color=COL[color_key(case)],
                label=label(case, args.ne, args.nu_exp), **line_style(args, cases, case, 1.7 if q == 'V' else 1.0))
    if q == 'V' and not linear:
        ax.set_yscale('symlog', linthresh=args.linthresh, linscale=0.5)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xlim(0, args.nrev)
    ax.set_xlabel('time (revolutions)')
    ax.set_ylabel(f'({q} - {q}0) / {q}0')
    what = 'tracer variance V = sum m p^2' if q == 'V' else 'mass M = sum m p'
    style_ax(ax, f'swtc1 {ICS[j]}, NE{args.ne}, semi-discrete exp(At): relative change in {what}')
    ax.legend(fontsize=7.5, loc='upper left', bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    tag = 'gauss' if j == 0 else 'bell'
    out = os.path.join(args.out, f'{"variance" if q == "V" else "mass"}_{tag}_ne{args.ne}-sc{args.sc}'
                                 f'{vtag(args)}-rev{args.nrev}{"_linear" if linear else ""}.png')
    fig.savefig(out)
    plt.close(fig)
    print(out)


def _run(a):
    return run(*a)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mats', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--ne', type=int, default=15)
    p.add_argument('--sc', type=int, default=4)
    p.add_argument('--velocity', default='analytic', help='analytic or curlpsi (swtc1-opmat.sh velocity)')
    p.add_argument('--nrev', type=int, default=1)
    p.add_argument('--per-rev', type=int, default=96, help='output times per revolution')
    p.add_argument('--nu-exp', type=float, default=3.0)
    p.add_argument('--cases', nargs='+', default=['all'])
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--linthresh', type=float, default=1e-9, help='symlog linear range, variance')
    p.add_argument('--linthresh-mass', type=float, default=1e-16, help='symlog linear range, mass')
    p.add_argument('--replot', action='store_true')
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    cases = ALL if args.cases == ['all'] else args.cases
    if not args.replot:
        with Pool(args.jobs) as pool:
            for case, out in pool.imap_unordered(_run, [(args, c) for c in cases]):
                print(f'done {case}: {out}', flush=True)
    report(args, cases)
    plot(args, cases)
    for j in range(2):
        for q in ('V', 'M'):
            plot_one(args, cases, j, q)
        plot_one(args, cases, j, 'V', linear=True)


if __name__ == '__main__':
    main()
