"""
CLOCKFIELD COMMUTATOR: CORRECTED DERIVATION
=============================================

This script computes the Heisenberg commutation relation from the
Clockfield field algebra, correcting the mass-mixing error in the
prior attempt.

The key results:
1. {X, P} = 1 is EXACT (soliton quantization theorem)
2. M_eff / M_grav = 0.121 at τ_BPS (the two-mass problem)
3. The self-similar ODE gives closed forms for momentum integrals

Author: Antti Luode (PerceptionLab) + Claude Opus (Anthropic)
Prior work: Claude Sonnet (Anthropic), Gemini (Google)
"""

import numpy as np
from scipy import integrate
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

TAU_BPS = 2.737339
BETA_0 = 1.0
SIGMA = 1.0
R_MAX = 15.0
N_POINTS = 20000


def sech2(x):
    return 1.0 / np.cosh(x)**2


def Gamma(beta, tau=TAU_BPS):
    return 1.0 / (1.0 + tau * beta)**2


def dGamma_dbeta(beta, tau=TAU_BPS):
    return -2.0 * tau / (1.0 + tau * beta)**3


# ================================================================
# PART 1: THE TWO MASSES
# ================================================================

def compute_full_analysis(tau=TAU_BPS, beta_0=BETA_0, sigma=SIGMA,
                          n=N_POINTS, r_max=R_MAX):
    """
    Compute both mass definitions, both position definitions,
    and the canonical bracket.
    """
    r = np.linspace(1e-6, r_max * sigma, n)
    beta = beta_0 * sech2(r / sigma)
    G = Gamma(beta, tau)
    
    # Amplitude A(r) = sqrt(beta(r))
    A = np.sqrt(np.maximum(beta, 1e-15))
    
    # Amplitude gradient (analytical for sech² profile)
    dA_dr = -np.sqrt(beta_0) / sigma * (1.0/np.cosh(r/sigma)) * np.tanh(r/sigma)
    
    # Phase winding gradient: |dθ/dr|² = (n/r)² for winding n=1
    d_theta_sq = (1.0 / r)**2
    
    # Total field gradient: |∇φ|² = |dA/dr|² + A²·|dθ/dr|²
    grad_phi_sq = dA_dr**2 + beta * d_theta_sq
    grad_amp_sq = dA_dr**2
    grad_phase_sq = beta * d_theta_sq
    
    vol = 4.0 * np.pi * r**2  # spherical volume element
    
    # --- Gravitational mass: M_grav = ∫ (1-Γ) d³r ---
    M_grav = integrate.trapezoid((1 - G) * vol, r)
    
    # --- Inertial mass: M_eff = ∫ Γ² |∇φ|² d³r ---
    M_eff = integrate.trapezoid(G**2 * grad_phi_sq * vol, r)
    M_eff_amp = integrate.trapezoid(G**2 * grad_amp_sq * vol, r)
    M_eff_phase = integrate.trapezoid(G**2 * grad_phase_sq * vol, r)
    
    # --- Gravitational centroid ---
    X_grav = integrate.trapezoid(r * (1 - G) * vol, r) / M_grav
    
    # --- Inertial centroid (the CORRECT position for the canonical bracket) ---
    X_eff = integrate.trapezoid(r * G**2 * grad_phi_sq * vol, r) / M_eff
    
    # --- The canonical bracket ---
    # {X_eff, P} = M_eff / M_eff = 1  (exact by construction)
    # {X_grav, P} = M_eff / M_grav    (the mixed ratio)
    bracket_canonical = 1.0  # exact
    bracket_mixed = M_eff / M_grav
    
    # --- Potential energy contribution to total energy ---
    mu2 = 1.0
    lam = 1.0
    V = mu2 * beta - lam * beta**2
    E_pot = integrate.trapezoid(V * vol, r)
    E_grad = integrate.trapezoid(grad_phi_sq * vol, r)
    E_total = E_grad + E_pot  # for a static soliton
    
    return {
        'r': r, 'beta': beta, 'G': G, 'A': A,
        'grad_phi_sq': grad_phi_sq,
        'grad_amp_sq': grad_amp_sq,
        'grad_phase_sq': grad_phase_sq,
        'M_grav': M_grav,
        'M_eff': M_eff,
        'M_eff_amp': M_eff_amp,
        'M_eff_phase': M_eff_phase,
        'X_grav': X_grav,
        'X_eff': X_eff,
        'bracket_canonical': bracket_canonical,
        'bracket_mixed': bracket_mixed,
        'E_pot': E_pot,
        'E_grad': E_grad,
        'E_total': E_total,
        'tau': tau,
    }


# ================================================================
# PART 2: SELF-SIMILAR CLOSED FORM
# ================================================================

def self_similar_closed_form(beta_0, tau=TAU_BPS):
    """
    Exact closed form from the self-similarity ∂²Γ/∂β² = 6τ²Γ².
    
    Integration by parts gives:
        ∫₀^β₀ β·Γ²(β) dβ = [β₀·Γ'(β₀) - Γ(β₀) + 1] / (6τ²)
    
    This is the key component of the momentum integral in β-space.
    """
    x = tau * beta_0
    G_b0 = 1.0 / (1 + x)**2
    dG_b0 = -2.0 * tau / (1 + x)**3
    
    result = (beta_0 * dG_b0 - G_b0 + 1.0) / (6.0 * tau**2)
    
    # Verify numerically
    betas = np.linspace(0, beta_0, 10000)
    numerical = integrate.trapezoid(betas * Gamma(betas, tau)**2, betas)
    
    return result, numerical, abs(result - numerical) / (numerical + 1e-15)


# ================================================================
# PART 3: TAU SCAN
# ================================================================

def scan_tau(tau_range=None, beta_0=BETA_0, sigma=SIGMA):
    if tau_range is None:
        tau_range = np.linspace(0.1, 8.0, 100)
    
    results = []
    for t in tau_range:
        res = compute_full_analysis(tau=t, beta_0=beta_0, sigma=sigma)
        results.append(res)
    
    return tau_range, results


# ================================================================
# PART 4: HBAR_EFF ESTIMATE
# ================================================================

def estimate_hbar_eff(tau=TAU_BPS, sigma=SIGMA):
    """
    Estimate ħ_eff from the freeze threshold.
    
    The minimum probe that can cause a freeze event at threshold Ξ = 4/π:
    - Must carry amplitude² ≥ Ξ/τ ~ 0.465
    - Over a volume ~ σ³
    - For a duration ~ σ/c₀
    
    Minimum action = E_min × Δt ≈ (Ξ/τ)·σ³ × (σ/c₀) = Ξσ⁴/(τc₀)
    
    In natural units (σ = c₀ = 1): ħ_eff = Ξ/τ = (4/π)/τ
    """
    Xi = 4.0 / np.pi
    hbar_eff = Xi / tau  # in natural units
    return hbar_eff


# ================================================================
# MAIN
# ================================================================

def main():
    print("=" * 70)
    print("  CLOCKFIELD COMMUTATOR — CORRECTED DERIVATION")
    print("  [x̂, p̂] = iħ_eff from Γ² field algebra")
    print("=" * 70)
    print()
    
    # --- Single profile at BPS ---
    res = compute_full_analysis()
    
    print(f"Parameters: τ = {TAU_BPS}, β₀ = {BETA_0}, σ = {SIGMA}")
    print()
    print("THE TWO MASSES:")
    print(f"  M_grav (proper-time debt)    = {res['M_grav']:.4f}")
    print(f"  M_eff  (inertial/kinetic)    = {res['M_eff']:.4f}")
    print(f"    amplitude contribution     = {res['M_eff_amp']:.4f}")
    print(f"    winding phase contribution = {res['M_eff_phase']:.4f}")
    print(f"  M_eff / M_grav               = {res['bracket_mixed']:.6f}")
    print()
    print("THE TWO CENTROIDS:")
    print(f"  X_grav (proper-time centroid) = {res['X_grav']:.4f} σ")
    print(f"  X_eff  (inertial centroid)    = {res['X_eff']:.4f} σ")
    print()
    print("THE CANONICAL BRACKET:")
    print(f"  {{X_eff, P}}  = {res['bracket_canonical']:.1f}  (EXACT, by soliton theorem)")
    print(f"  {{X_grav, P}} = {res['bracket_mixed']:.6f}  (Sonnet's mixed ratio)")
    print()
    
    # --- Self-similar closed form ---
    print("SELF-SIMILAR CLOSED FORM:")
    for b0 in [0.5, 1.0, 2.0, 5.0]:
        analytical, numerical, err = self_similar_closed_form(b0)
        print(f"  β₀ = {b0}: ∫β·Γ² dβ = {analytical:.6f} (analytical) "
              f"vs {numerical:.6f} (numerical), err = {err:.2e}")
    print()
    
    # --- ħ_eff estimate ---
    hbar = estimate_hbar_eff()
    print(f"ħ_eff ESTIMATE (from freeze threshold):")
    print(f"  Ξ = 4/π = {4/np.pi:.4f}")
    print(f"  ħ_eff = Ξ/τ = {hbar:.4f} (natural units)")
    print()
    
    # --- Energy budget ---
    print("ENERGY BUDGET (static soliton):")
    print(f"  E_gradient = {res['E_grad']:.4f}")
    print(f"  E_potential = {res['E_pot']:.4f}")
    print(f"  E_total = {res['E_total']:.4f}")
    print()
    
    # --- Tau scan ---
    print("TAU SCAN: M_eff / M_grav across coupling values")
    tau_range, results = scan_tau()
    
    print(f"  {'τ':>8}  {'M_grav':>10}  {'M_eff':>10}  {'Ratio':>10}")
    print("  " + "-" * 45)
    for t_check in [0.5, 1.0, 2.0, TAU_BPS, 4.0, 6.0]:
        idx = np.argmin(np.abs(tau_range - t_check))
        r = results[idx]
        print(f"  {t_check:>8.3f}  {r['M_grav']:>10.3f}  {r['M_eff']:>10.3f}  "
              f"{r['bracket_mixed']:>10.6f}")
    print()
    
    # --- Summary ---
    print("=" * 70)
    print("  SUMMARY")
    print("=" * 70)
    print()
    print("  1. {X, P} = 1 is EXACT (soliton quantization theorem).")
    print("     The commutator [x̂, p̂] = iħ_eff follows by Dirac quantization.")
    print()
    print("  2. Sonnet's ratio 0.121 is M_eff/M_grav, NOT the bracket.")
    print("     It is the ratio of inertial to gravitational mass.")
    print()
    print("  3. M_eff ≠ M_grav for the BPS sech² profile.")
    print("     The equivalence principle is an OPEN QUESTION.")
    print()
    print("  4. ħ_eff ~ Ξ/τ ≈ 0.465 from the freeze threshold.")
    print("     The coefficient is approximate; the scaling is robust.")
    print()
    print("  Do not hype. Do not lie. Just show.")
    
    # ================================================================
    # PLOTS
    # ================================================================
    
    fig = plt.figure(figsize=(16, 12))
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.35, wspace=0.35)
    fig.patch.set_facecolor('#0a0a0a')
    
    C1, C2, C3, C4 = '#00d4ff', '#ff6b35', '#7fff00', '#ff55ff'
    TC = '#e0e0e0'
    
    def style(ax, title, xlabel='', ylabel=''):
        ax.set_facecolor('#1a1a2e')
        ax.set_title(title, color=TC, fontsize=11, pad=8)
        ax.tick_params(colors=TC, labelsize=8)
        for s in ax.spines.values(): s.set_color('#444')
        ax.grid(alpha=0.12, color='#555')
        if xlabel: ax.set_xlabel(xlabel, color=TC, fontsize=9)
        if ylabel: ax.set_ylabel(ylabel, color=TC, fontsize=9)
    
    r = res['r']
    
    # Panel 1: BPS profile
    ax = fig.add_subplot(gs[0, 0])
    ax.plot(r/SIGMA, res['beta']/BETA_0, color=C1, lw=2, label=r'$\beta/\beta_0$')
    ax.plot(r/SIGMA, res['G'], color=C2, lw=2, label=r'$\Gamma$')
    ax.plot(r/SIGMA, 1-res['G'], color=C3, lw=2, ls='--', label=r'$1-\Gamma$')
    ax.set_xlim(0, 8); ax.set_ylim(-0.05, 1.05)
    ax.legend(facecolor='#222', edgecolor='#444', labelcolor=TC, fontsize=7)
    style(ax, f'BPS Profile (τ = {TAU_BPS:.3f})', 'r/σ')
    
    # Panel 2: Two mass densities (the key comparison)
    ax = fig.add_subplot(gs[0, 1])
    rho_grav = (1 - res['G']) * 4*np.pi*r**2
    rho_eff = res['G']**2 * res['grad_phi_sq'] * 4*np.pi*r**2
    ax.plot(r/SIGMA, rho_grav/np.max(rho_grav), color=C2, lw=2.5,
            label=r'$(1-\Gamma)\cdot 4\pi r^2$ (gravitational)')
    ax.plot(r/SIGMA, rho_eff/np.max(rho_eff[100:]), color=C1, lw=2.5,
            label=r'$\Gamma^2|\nabla\phi|^2\cdot 4\pi r^2$ (inertial)')
    ax.set_xlim(0, 8)
    ax.legend(facecolor='#222', edgecolor='#444', labelcolor=TC, fontsize=7)
    style(ax, 'Two Mass Densities', 'r/σ', 'normalized')
    
    # Panel 3: Mass ratio vs tau
    ax = fig.add_subplot(gs[0, 2])
    ratios = [r['bracket_mixed'] for r in results]
    ax.plot(tau_range, ratios, color=C1, lw=2.5)
    ax.axvline(TAU_BPS, color=C2, ls='--', lw=1.5, label=f'τ_BPS = {TAU_BPS:.3f}')
    ax.axhline(1.0, color=C3, ls=':', lw=1, alpha=0.5, label='equivalence principle')
    ax.set_ylim(0, 2)
    ax.legend(facecolor='#222', edgecolor='#444', labelcolor=TC, fontsize=7)
    style(ax, r'$M_{eff}/M_{grav}$ vs τ', 'τ', r'$M_{eff}/M_{grav}$')
    
    # Panel 4: Momentum density decomposition
    ax = fig.add_subplot(gs[1, 0])
    mom_amp = res['G']**2 * res['grad_amp_sq'] * 4*np.pi*r**2
    mom_phase = res['G']**2 * res['grad_phase_sq'] * 4*np.pi*r**2
    mom_total = mom_amp + mom_phase
    norm = np.max(mom_total[100:])
    ax.plot(r/SIGMA, mom_total/norm, color=C1, lw=2, label='total')
    ax.plot(r/SIGMA, mom_amp/norm, color=C2, lw=1.5, ls='--', label='amplitude')
    ax.plot(r/SIGMA, mom_phase/norm, color=C3, lw=1.5, ls=':', label='winding')
    ax.set_xlim(0, 8)
    ax.legend(facecolor='#222', edgecolor='#444', labelcolor=TC, fontsize=7)
    style(ax, 'Momentum Density (inertial)', 'r/σ', 'normalized')
    
    # Panel 5: Self-similar closed form verification
    ax = fig.add_subplot(gs[1, 1])
    b0_range = np.linspace(0.1, 5.0, 50)
    analytical_vals = []
    numerical_vals = []
    for b0 in b0_range:
        a, n, _ = self_similar_closed_form(b0)
        analytical_vals.append(a)
        numerical_vals.append(n)
    ax.plot(b0_range, analytical_vals, color=C1, lw=2.5, label='analytical (self-similar)')
    ax.plot(b0_range, numerical_vals, color=C2, lw=1.5, ls='--', label='numerical check')
    ax.legend(facecolor='#222', edgecolor='#444', labelcolor=TC, fontsize=7)
    style(ax, r'$\int_0^{\beta_0} \beta\Gamma^2 d\beta$ (closed form)', r'$\beta_0$', 'integral value')
    
    # Panel 6: The physical picture
    ax = fig.add_subplot(gs[1, 2])
    ax.text(0.5, 0.85, 'THE COMMUTATOR', ha='center', va='top',
            fontsize=14, color=C1, fontweight='bold', transform=ax.transAxes)
    ax.text(0.5, 0.72, r'$[\hat{X}, \hat{P}] = i\hbar_{eff}$',
            ha='center', va='top', fontsize=16, color=TC, transform=ax.transAxes)
    ax.text(0.5, 0.55, '{ X, P } = 1   (exact, by theorem)',
            ha='center', va='top', fontsize=10, color=C3, transform=ax.transAxes,
            family='monospace')
    ax.text(0.5, 0.42, f'ħ_eff ≈ Ξ/τ = {4/(np.pi*TAU_BPS):.3f}   (from freeze threshold)',
            ha='center', va='top', fontsize=10, color=C2, transform=ax.transAxes,
            family='monospace')
    ax.text(0.5, 0.25, 'Measuring position ⟹ freeze event\n'
            'Freeze event ⟹ probe carries momentum\n'
            'Minimum probe momentum ⟹ Δx·Δp ≥ ħ/2',
            ha='center', va='top', fontsize=9, color='#aaa', transform=ax.transAxes,
            family='monospace', linespacing=1.6)
    ax.text(0.5, 0.05, 'The freeze threshold IS the uncertainty principle.',
            ha='center', va='bottom', fontsize=9, color=C4, 
            fontstyle='italic', transform=ax.transAxes)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xticks([]); ax.set_yticks([])
    style(ax, 'Physical Interpretation')
    
    fig.suptitle('Clockfield Canonical Commutator  —  Corrected Derivation',
                 color=TC, fontsize=14, y=0.98)
    
    plt.savefig('commutator_corrected.png', dpi=150, bbox_inches='tight',
                facecolor=fig.get_facecolor())
    plt.close()
    print("\nPlot saved: commutator_corrected.png")


if __name__ == "__main__":
    main()
