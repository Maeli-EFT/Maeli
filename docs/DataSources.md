# Where the numbers come from

Every number in the likelihood comes from a published source: an
experimental paper or note for the data, a theory paper for the SM and
SMEFT predictions. This page lists them per class and dataset. Where we
made a choice ourselves (symmetrizing errors, projecting to future
luminosities, an SM value a paper does not give), it says so in one
sentence; those choices have no separate reference.

Each block has its own covariance; different blocks are added as
independent. Some measurements in different blocks share events, SM
inputs or systematic uncertainties; the main cases and our approximations
are listed per class under "Our choices". A projection, a correlation set
to zero where none is published, or a prediction of our own is a
modeling input, marked as such.

Conventions used throughout: theory = SM + SMEFT shift (additive);
Wilson coefficients are dimensionless with Λ = 1 TeV; Warsaw basis in
the symmetric (DsixTools) convention, so a prediction given in the
independent basis is multiplied by the flavor multiplicity
(C_independent = m · C_symmetric).

## Z- and W-pole observables (`ZandWpole_ee`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| LEP Z lineshape (Γ_Z, σ_had, R_ℓ, A_FB^ℓ) | the LEP combination revised by P. Janot and S. Jadach, Phys. Lett. B 803 (2020) 135319, arXiv:1912.02067, Table B.13 (non-universal fit, with its correlation matrix) | central values: PDG 2025 [1], Sec. 10, except R_e, R_μ, R_τ: Γ_had/Γ_ℓ from the partial widths of Dubovyk et al., JHEP 08 (2019) 113, arXiv:1906.08815, at the PDG 2025 inputs (see "R_e, R_μ, R_τ" below); theory errors: see "SM theory errors" below | [2] |
| LEP/SLD heavy flavor and asymmetries (R_b, R_c, A_FB^c, A_f) | ALEPH, DELPHI, L3, OPAL, SLD et al., Phys. Rept. 427 (2006) 257, hep-ex/0509008v3 (Tables 5.10, 5.11, Table 3.6, Eqs. (4.9)–(4.10)); A_FB^b = 0.0996 ± 0.0016 from PDG 2025 [1], Table 10.3, which includes the massive-b QCD correction of W. Bernreuther et al., arXiv:1611.07942 (discussion after Eq. (4.11)); the LEP/SLD fit has 0.0992 (Table 5.10), and the correlation coefficients are those of that fit | central values: PDG 2025 [1], Sec. 10; theory errors: see "SM theory errors" below | [2] |
| A_s^FB (LEP), A_s (SLD) | PDG 2025 [1] (the strange extractions keep the flavor assumptions of the individual analyses: DELPHI fixes the u and d asymmetries, OPAL relates d and s, SLD uses the other flavor parameters; hep-ex/0509008v3, Appendix F) | A_s^FB: (3/4) A_e A_s of [4] at the PDG 2025 inputs, 0.103275 (see "A_s^FB" below); A_s: PDG 2025 [1] | [2] |
| M_W | 80.361 ± 0.008 GeV: the preliminary combination of CMS, ATLAS, LHCb and D0 by G. Bozzi and M. Schott, arXiv:2506.01887v1, Sec. 3.3 and Table 3. Its ATLAS input is ATLAS-CONF-2023-004, 80360 ± 16 MeV (its Ref. [162]); the later ATLAS paper, arXiv:2403.15085, has 80366.5 ± 15.9 MeV. The PDG 2025 value is not used: 80.3692 ± 0.0133 GeV (W listing; 80.369 ± 0.013 in the EW review, Eq. (10.32)) | PDG 2025 [1], Table 10.5 (indirect) | [2] |
| Γ_W | 2.085 ± 0.042 GeV: the PDG 2024 W listing (the average of LEP and the Tevatron; PDG 2025 averages 2.14 ± 0.05 GeV); m_W and Γ_W are treated as independent measurements | PDG 2025 [1], Eq. (10.69) | [2] |
| FCC-ee projection (the same observables without A_mu, A_b, A_c, A_s, which need beam polarization; plus R_s) | absolute errors of Γ_Z, σ_had, R_b, m_W and Γ_W: the FCC Feasibility Study Report, Eur. Phys. J. C 85 (2025) 1468, arXiv:2505.00272v1, Table 2 (for R_b (0.25, 0.30)·10⁻⁶ statistical and systematic, which differs from the relative 1.2 and 1.6 ppm of the note below; the m_W and Γ_W errors combine threshold and kinematic methods); the other ratios and the asymmetries: "Prospects in electroweak, Higgs and top physics at FCC" (FCC input to the 2026 European Strategy, 2025, DOI 10.17181/n2emg-43f06, version of 31 March 2025, Table 5, which also agrees with Table 2 for Γ_Z, σ_had, m_W, Γ_W in its Tables 4 and 6), A_e from the polarized τ forward-backward asymmetry and A_τ from the mean τ polarization, the combined rows not used; theory errors from [3] | central = the SM value of the current data (R_s, and R_e, R_μ, R_τ: from the partial widths of Dubovyk et al., JHEP 08 (2019) 113, arXiv:1906.08815) | [2] |
| FCC-ee Z-pole angular ratios R_ee^i, R_eμ^i (`Zpole_Rel_angular_ratios`; only without theory errors, S3) | statistical projection for 125 ab⁻¹ following M. Riembau, Phys. Rev. Lett. 134 (2025) 221802, arXiv:2501.05508; 14 keV energy-offset uncertainty (the point-to-point contribution to the m_Z uncertainty in Table 24 of arXiv:2505.00272) | tree-level cross sections, with effective Z couplings fixed by the SM predictions of Γ_Z, σ_had, R_e, R_μ, A_e, A_μ of the current data | the shifts [2] of those six observables, propagated; tree-level four-lepton contact terms (own calculation) |

[1] Particle Data Group, Review of Particle Physics, 2025 update,
Sec. 10 (Electroweak model and constraints on new physics).

[2] A. Biekötter and B. D. Pecjak, "Analytic results for electroweak
precision observables at NLO in SMEFT", JHEP 07 (2025) 134, arXiv:2503.07724v1 (LO and NLO
linear shifts of its GF_aEW_MZ scheme, real parts, at m_Z = μ = 91.188 GeV,
m_t = 172.6 GeV, m_H = 125.1 GeV, G_F = 1.1663787·10⁻⁵ GeV⁻², 1/α = 128.946,
α_s = 0.118; the scale of the observables for running is 91.1876 GeV). Our own
one-loop calculation confirms them. The tree-level quadratic terms of the Z- and W-pole
observables are our own calculation in the same
scheme and at the same input point, whose linear terms reproduce the LO
shifts of [2]; real parts of flavor-diagonal coefficients only.

[3] J. de Blas et al., "Theoretical and phenomenological aspects of the
Electroweak physics WG studies for the 2026 ESPPU Physics Briefing Book",
arXiv:2609.18607 (Tables 1–8).

Alternative SM set (`EWPOSMSet -> "Legacy"`, current data only): it
changes only the SM predictions of the Current Z-pole observables, to those
of V. Bresó-Pla, A. Falkowski and M. González-Alonso, JHEP 08 (2021) 021,
arXiv:2103.12074v1, Table 1, and sets their theory errors to zero. The two
W predictions and their theory errors stay as in the default, and the
FCC-ee projections keep their scenario errors. Exception: the Legacy value
of A_s^FB, 0.10308, is not in that paper (its Table 1 has the SLD A_s, not
A_s^FB); the same number appears in Bellafronte, Dawson and Giardino,
arXiv:2304.00029v3, Table III.

Our choices:
- **Correlations of the current data:** the eight lineshape observables
  use the marginal of Table B.13 of arXiv:1912.02067 over m_Z; the four
  non-trivial block matrices coincide with Table VII of L. Allwicher et al.,
  arXiv:2302.11584v3; the grouping into
  blocks (heavy flavor, LEP τ polarization) follows Table 1 of
  arXiv:2103.12074v1. Three published correlations are therefore left
  out: the SLC beam-polarization correlations of the combined A_ℓ with A_b
  and A_c (+0.09, +0.05; hep-ex/0509008v3, Sec. 7.1), whose translation to
  the individual lepton rows is not unique, and the eight cross-correlations of the
  joint heavy-flavor fit (hep-ex/0509008, Table 5.11) between R_b, R_c,
  A_FB^b, A_FB^c and A_b, A_c (−0.08, +0.04, +0.06, −0.02 and +0.04, −0.06,
  +0.01, +0.04), which would lower the LEP χ² at the SM point by 0.137 (that
  fit has A_FB^b = 0.0992; no joint covariance was published for PDG's
  0.0996), and the correlation +0.012 of the LEP τ-polarization A_e and A_τ
  (+0.010 on the χ²).
- **m_Z:** the fit of Table B.13 has nine parameters; the eight observables
  kept are the marginal over m_Z, which is correct on its own. With
  `"ParametricSM"` and the PDG 2025 m_Z prior (about 92% LEP), the prior's
  correlation with them is dropped. For m_Z fitted to the lineshape alone,
  the shipped construction gives a value 0.40 MeV higher (error 0.004 MeV
  smaller) than the full Table B.13 with the CDF measurement as the only
  external constraint (CDF, Science 376 (2022) 170: 91.1923 ± 0.0071 GeV);
  0.38 MeV of it is the effect of the mass correlations
  (the same measurements without them). Nothing is counted twice; adding
  the m_Z row of Table B.13 to the PDG prior would.
- **R_e, R_μ, R_τ:** the SM values are the flavor-specific ratios
  Γ_had/Γ_e, Γ_had/Γ_μ, Γ_had/Γ_τ of the partial widths of arXiv:1906.08815
  at the PDG 2025 inputs, 20.7314, 20.7314, 20.7784.
  They differ by 0.016 from the values 20.747 (e, μ) and 20.794 (τ) of PDG 2025's
  Table 10.3, which correspond numerically to a normalization to the width averaged over
  the three leptons (20.7472, and 20.7942 after multiplication by Γ_e/Γ_τ), and
  agree with the partial widths of its Table 10.4 (20.733, 20.733, 20.780)
  within 0.002. The difference of 0.016 is 2.6 times the theory error and a third
  to a half of the LEP errors; with PDG's values the LEP χ² at the SM point would be lower by
  1.55.
- **A_s^FB:** the SM value is (3/4) A_e A_s of [4] at the PDG 2025 inputs,
  0.103275 (PDG 2025's Table 10.3 lists 0.1027). The A_e and A_s of that table give (3/4) A_e A_s = 0.1031, so that the value of [4]
  is consistent with the A_e and A_s used here. The other asymmetries keep their Table 10.3 values. The LEP χ²
  at the SM point is 20.12 (20.08 with 0.1027).
- **The W measurements** have the measurement key `"LEP"`, which does not name
  the experiments.
- **SM theory errors (LEP and SLD data):** the intrinsic
  (missing-higher-order) error of each SM prediction: Γ_Z 0.4 MeV, σ_had
  0.006 nb, R_ℓ 0.006, R_b 1·10⁻⁴ and R_c 5·10⁻⁵
  from I. Dubovyk et al., arXiv:1906.08815 (Table 8); the asymmetries from
  its sin²θ_eff errors propagated (4.3·10⁻⁵ for leptons, 5.3·10⁻⁵ for b
  quarks; the b value is our proxy for c and s, for which the paper gives
  no error); m_W 4 MeV (hep-ph/0311148; PDG 2025 [1], Eq. (10.70)); Γ_W
  1 MeV, an adopted allowance rather than a missing-higher-order estimate
  (PDG's 1 MeV after its Eq. (10.69) is almost entirely the α_s parametric
  error; with `"ParametricSM"` it overlaps partly with the α_s response,
  0.37 MeV at today's prior; removing it would change the total error by 0.03%). Not the uncertainties of PDG's Table 10.3, which contain the
  uncertainty of the input parameters. All are at most a quarter of the
  experimental error, except for m_W (a half).
- **FCC-ee theory errors:** four scenarios
  (`EWPOTheory -> "S0" | "S1" | "S2" | "S3"`, default "S1"). Each theory
  error is the SM-prediction error (Table 5 of [3]) and the extraction
  errors (background subtraction, QED and QCD Monte Carlo: Tables 1–3)
  added in quadrature. S0 takes the conservative estimates of both; S1 the
  aggressive SM-prediction and the conservative extraction estimates, except
  that an observable with no extraction estimate (A_e, Γ_W) keeps the
  conservative SM-prediction error. For m_W, S0 takes as extraction error
  the 0.6 MeV theory error of the WW threshold cross section (Table 8 of
  [3]) in place of the 0.3 MeV of Table 2, which S1 keeps: the two estimate
  the same uncertainty, so they are not added; S2
  the aggressive estimates of both (a source without an aggressive
  estimate counts as zero); S3 has no theory error. The asymmetries
  take the sin²θ_eff error, propagated with all effective mixing angles
  shifted together; Γ_W takes the leptonic and hadronic partial-width
  errors (Table 6) as fully correlated; the τ-polarization background
  error enters A_τ (the mean τ polarization is −A_τ).
- **Alternative FCC-ee theory errors:** `BuildLikelihood[…, DataOverrides ->
  FCCeeThErr2025]` replaces the S1 and S2 theory errors of the 18 scalar
  measurements by absolute errors that follow the prescription of
  arXiv:2507.03073v2 (Appendix A). Table I of that paper gives rounded
  relative total errors including the experimental ones, so the values here
  agree with it only within the rounding. For R_s, which that paper does
  not have, the R_c error is rescaled by 0.21984/0.1722. All other
  errors, central values and selections are unchanged.
- **R_s and A_FB^s theory errors:** no strange-specific estimates exist;
  R_s takes the relative SM-prediction error of R_c and the relative
  extraction error of R_b, A_FB^s those of A_FB^c and A_FB^b.
- **A_e and A_τ:** from τ polarization alone (the FCC note above, Table 5,
  rows "from τ polarisation"); its "combined" rows also contain the
  A_FB^e and A_FB^τ measurements, which the fit has separately.
- **FCC-ee correlations:** the correlation matrices of the current data
  (lineshape: arXiv:1912.02067, Table B.13; heavy flavor: hep-ex/0509008,
  Table 5.11) are reused; A_e and A_τ are uncorrelated. Theory errors are uncorrelated
  between observables.
- **Scenario names in other papers:** S0, S2 and S3 correspond to the
  scenarios CONS, AGGR and EXP of arXiv:2612.04481. The scenarios S1, S2, S3
  of arXiv:2507.03073 (also used in arXiv:2608.10064 and arXiv:2611.15807)
  have other errors: its S1 follows the recipe of our S1 with the
  estimates of `FCCeeThErr2025`, its S2 has no extraction errors.
- **Absolute shifts:** the SMEFT shifts of [2] are added as absolute changes
  of an observable. Taken as relative changes, normalized to the one-loop SM
  values of the same calculation and multiplied by the SM value used here,
  they would be 3% (A_ℓ, A_FB^b, A_FB^c, A_FB^s) and 6% (A_FB^ℓ) smaller and
  the same within 1% for the other observables, a difference of higher order.
- **C_H** enters the pole observables first at two loops and is not included.
- **Angular ratios:** R_ee^i = F_e/B_e and R_eμ^i = F_e/F_μ in 20 slices of
  cos θ (width 0.05 from 0 to 0.95, then [0.95, 0.99]) at √s = m_Z. Errors
  are Poisson, with the correlation between R_ee^i and R_eμ^i (shared
  forward electrons) and the energy offset as a fully correlated systematic.
  Both photon propagators have the constant coupling α(m_Z²); its running to
  the momentum transfer of the t channel is not included. No theory or
  detector uncertainty has been estimated, so the ratios enter only S3, which therefore has one
  observable more than S0–S2. They use the same events as A_FB^e and
  A_FB^μ and are treated as independent of them. The s-channel Z has the
  running width, 1/(s − m_Z² + i s Γ_Z/m_Z), the convention of m_Z and Γ_Z.

## SM input parameters (`ParametricSM`) and their priors

With `"ParametricSM"` the SM predictions of the Z- and W-pole observables
depend on m_Z, m_t, m_H, α_s(m_Z) and the on-shell α(m_Z²).

| Quantity | Source |
|---|---|
| Z-pole widths, ratios, σ_had, sin²θ_eff, asymmetries | I. Dubovyk, A. Freitas, J. Gluza, T. Riemann and J. Usovitsch, JHEP 08 (2019) 113, arXiv:1906.08815v2 (Eqs. (2.5), (2.9), (3.6), Tables 1, 3, 7, 8; the journal version differs in some coefficients of Table 7) [4] |
| m_W | M. Awramik, M. Czakon, A. Freitas and G. Weiglein, Phys. Rev. D 69 (2004) 053006, hep-ph/0311148v3 (Eqs. (6), (7), (9)) [5] |
| Γ_W | one-loop width of A. Denner and T. Sack, Z. Phys. C 46 (1990) 653 (the weak correction −0.00353 of its Table 7, held fixed), with the m_W of [5] and the QCD corrections for massless quarks through α_s⁴ of P. A. Baikov, K. G. Chetyrkin and J. H. Kühn, Phys. Rev. Lett. 101 (2008) 012002, arXiv:0801.1821 |
| Reference point and today's input errors (`SMInputsPDG2025`, `SMInputErrorsPDG2025`, `SMInputPriorsPDG2025`) | PDG 2025 [1], Sec. 10, except m_H = 125.20 ± 0.11 GeV from the PDG 2025 Higgs listing (the review's Table 10.5 has 125.1); α(m_Z²) (on shell) from Δα_had^(5) = 0.02758 ± 0.00010 and the leptonic Δα_lep = 0.031497686 of M. Steinhauser, Phys. Lett. B 429 (1998) 158, hep-ph/9803313 (Table 1); the m_t error (0.61 GeV) is the direct average (0.31) and the pole-mass interpretation error (0.52) in quadrature |
| Running of the b and c masses | the fits of [4] hold m̄_b(m_Z), m̄_c(m_Z) fixed; Maeli holds m̄_b(m̄_b) = 4.1859 GeV and m̄_c(m̄_c) = 1.2729 GeV fixed (the Higgs predictions use the PDG 2025 values 4.183 and 1.273 GeV; for the slopes the difference does not matter), which adds d ln Γ_b/dα_s = 0.0478 and d ln Γ_c/dα_s = 0.0092 to the hadronic widths and ratios (five-loop MS-bar running with RunDec, F. Herren and M. Steinhauser, Comput. Phys. Commun. 224 (2018) 333, arXiv:1703.03751, and the quark-mass terms of the hadronic radiators; checked by an independent four-loop calculation to 0.7%) |
| Angular ratios | first-order response through Γ_Z, σ_had, R_e, R_μ, A_e, A_μ and the explicit α and m_Z dependence (own calculation) |

The central values of the observables are unchanged by this option: only
their dependence on the inputs is added.

Prior set for FCC-ee (`SMInputPriorsFCCee`):

| Input | Value | Source |
|---|---|---|
| m_Z | 0.1 MeV | Z lineshape scan, 4 keV (stat) and 100 keV (syst): arXiv:2505.00272, Table 2 |
| m_t | 250 MeV | our benchmark for the HL-LHC, see below |
| m_H | 3.95 MeV | recoil mass: arXiv:2505.00272, Sec. 4.3.1 |
| α_s(m_Z) | 1·10⁻⁴ | our benchmark from the long-term lattice projection, see below |
| α(m_Z²) | 1·10⁻⁵ relative | our benchmark for future lattice determinations of the hadronic running, see below |

Our choices:
- **No measurement twice:** the future set holds only determinations that
  are not blocks of the data tree. The FCC-ee top-threshold scan and the
  on-peak determination of α(m_Z²) are blocks (`FCCee_tt_threshold`,
  `Zpole_Rel_angular_ratios`), so they are not in the set.
- **m_t:** 250 MeV is a benchmark, not a quoted projection. The Snowmass
  top-quark report, arXiv:2209.11267, projects for the HL-LHC
  0.4 GeV (experimental) and 0.25 GeV (theory), 0.5 GeV in total, on the
  pole mass (Table II), and 0.17 GeV on the direct (Monte Carlo) mass
  (Table I). Our 250 MeV
  equals the theory component alone.
- **α_s:** 1·10⁻⁴ is a benchmark. Table XIII of D. d'Enterria et al.,
  J. Phys. G 51 (2024) 090501, arXiv:2203.08271, projects the lattice
  determination to about 0.3% within a decade and 0.1% in the long term
  (1.2·10⁻⁴ at α_s = 0.118); 1·10⁻⁴ rounds the long-term value down.
- **α(m_Z²):** 1·10⁻⁵ relative is a benchmark. Today's lattice result,
  Δα_had^(5)(m_Z²) = 0.027821(34)(35) (A. Conigli et al., arXiv:2511.01623),
  corresponds to about 5·10⁻⁵ relative on α(m_Z²). A. Conigli et al.,
  arXiv:2607.03370, discuss targets of 3·10⁻⁵ and 10⁻⁵ on Δα_had (3.2·10⁻⁵
  and 1.1·10⁻⁵ relative on α): the first can be reached with a lattice
  uncertainty lower by 50% or more and a higher matching scale, the second
  would need factor-five improvements of the lattice and perturbative
  inputs. arXiv:2612.04481 uses 10⁻⁵ in its scenarios AGGR and EXP and
  3·10⁻⁵ in CONS; the latter can be set by hand.
- **m_H (FCC-ee):** 3.95 MeV is the value for a perfect muon momentum
  resolution; arXiv:2505.00272 quotes 4.74 MeV for the IDEA detector in the
  muon channel and 4 MeV as the goal.

## Top-pair threshold at FCC-ee (`AbovePole_ee`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| `FCCee_tt_threshold`: (m_t^pole, α_s(m_Z)) from the threshold scan | own fit of the scan of M. Defranchis, J. de Blas, A. Mehta, M. Selvaggi and M. Vos, JHEP 11 (2025) 020, arXiv:2503.18713 (statistical model of its Appendix B), with the cross section of QQbar_threshold 2.2.1 [6] | the bins are the inputs: central values = the PDG 2025 point | none |

[4], [5]: as cited in the table above.

[6] M. Beneke, Y. Kiyo, A. Maier and J. Piclum, arXiv:1605.03010, with
the corrections of arXiv:1711.10429 (N3LO non-relativistic QCD with
leading-log initial-state radiation).

Our choices:
- **Fit:** ten scan points of 41 fb⁻¹; the top width free, the top Yukawa
  coupling with a 3% prior, both profiled with the luminosity, beam-energy
  and beam-energy-spread nuisances; no α_s prior. The dependence on each
  parameter is taken from symmetric small variations (10 MeV on the mass,
  5·10⁻⁵ on α_s); with the one-sided steps of the reference the mass error
  is larger by about 1%.
- **Pole mass:** the scan measures the potential-subtracted mass
  m_t^PS(μ_f = 20 GeV). The block uses m_t^pole = m_t^PS + S(α_s), the
  static relation through O(α_s⁴) (M. Beneke, Phys. Lett. B 434 (1998) 115,
  hep-ph/9804241, and higher orders) at μ_R = m_Z, which defines its pole
  mass. No uncertainty is assigned to this conversion.
- **Theory error:** 25 MeV on the mass in S0 and S1 ([3], Table 8), none in
  S2 and S3.
- **Check:** at the settings of arXiv:2503.18713 the fit reproduces the
  totals and the statistical, y_t and α_s rows of its Table 3; two small
  beam-energy-spread rows on Γ_t are not reproduced (0.71 against 0.8 MeV,
  0.82 against 1.1 MeV).
- **Acknowledgment:** the scan driver and the fit are adapted from an
  implementation of this statistical model by A. Valenti.
- No SMEFT dependence: a top Yukawa coupling and width as in the SM.

## e⁺e⁻ → f f̄ above the Z pole at FCC-ee (`AbovePole_ee`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| e, μ, τ, b, s, c in bins of cos θ at 163, 240, 345, 365 GeV and t t̄ at 365 GeV (25 observables `FCCee_<ff>_cosTheta_<E>GeV`, 270 bins) | own projections (see below), Asimov; the method of arXiv:2411.02485 [7] for the hadronic ratios, extended to bins of cos θ, with the luminosities 19.2, 10.8, 0.42, 2.7 ab⁻¹ | own tree-level calculation, scheme {α(m_Z²), m_Z, G_F}, PDG 2025 inputs | own tree-level calculation, linear and quadratic (Warsaw basis, DsixTools names; imaginary parts set to zero) |

[7] arXiv:2411.02485 (its Sec. 2 and App. A: the hadronic-ratio fit, the
working points and the lepton counting). Maeli's predictions and lepton
asymmetry errors are its own and differ from Eqs. (B6), (B7) and from the
asymmetry errors of Sec. 2.5 there (see the physics notes).

Our choices:
- **Flavor tagging:** the ParticleNetIDEA tagger (F. Bedeschi, L. Gouskos
  and M. Selvaggi, arXiv:2202.03285, Fig. 5) with the angular profile of the
  tag efficiency of the IDEA fast simulation (arXiv:2406.08590, Fig. 7); two
  working points per flavor, re-optimized per energy (345 GeV takes those of
  365 GeV); 1% on each mistag rate; the efficiency in each angular bin fitted.
- **Charge tags:** for b and c the vertex-plus-kaon charge of ILD
  (arXiv:2403.09144; no FCC-ee study exists), for strange the jet charge of
  the FCC-ee fast-simulation study (Blekman and Gautam, slide 6 of their talk
  at the FCC-ee electroweak precision meeting, 31 January 2025; the method is
  summarized in the ECFA Higgs, electroweak, and top Factory Study,
  arXiv:2506.15390, Sec. 5.3.4) with a 0.2%
  uncertainty on its wrong-orientation rate (a benchmark).
- **Selection:** the lepton selection of arXiv:2206.08326 (0.98 for e, μ,
  0.9 for τ) and the hadron selection of ILD (arXiv:2403.09144; 0.80 / 0.763
  / 0.677 / 0.660 at 163 / 240 / 345 / 365 GeV, our interpolation).
- **Top:** the rate from 50% of the t t̄ events (an effective fraction
  matching the 0.12% of arXiv:2503.18713), the angular shape from 10%
  (arXiv:1807.02121, arXiv:2609.16342); stable tops at tree level.
- **Theory errors (scenario S0 only):** the conservative column of Table 7
  of [3] (250 GeV column for 163 and 240 GeV, 365 GeV column for 345 and
  365 GeV; strange takes the charm rows), with the 0.08% of σ_had added in
  quadrature to every rate and the asymmetry errors taken as relative;
  Bhabha 0.05% (cos θ > 0.72) and 0.2% (elsewhere), LEP divided by ten
  (an assumption). S1–S3 have no theory error on these bins.

## W pairs at LEP2 and W branching fractions (`AbovePole_ee`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| `LEP2_WW_total`: total e⁺e⁻ → W⁺W⁻ cross-section (CC03) at 182.7, 188.6, 191.6, 195.5, 199.5, 201.6, 204.9, 206.6 GeV | [8], Table E.2 (= Table 5.3), total errors, correlation of Table E.3 | YFSWW, [8] Table E.4 (M_W = 80.35 GeV); theory error of its Sec. 5.2.1 | own tree-level calculation (off-shell W bosons), applied as a relative change |
| `LEP2_WW_cosThetaW_{183,189,198,206}GeV`: shape of dσ/dcos θ_W⁻ for q q̄ eν + q q̄ μν, charged lepton more than 20° from the beam, nine of ten bins | [8], Table 5.6, normalized to the sum of the ten bins | the YFSWW / RacoonWW histogram of [8], Fig. 5.4, read from the figure's PostScript source | same |
| `LEP2_W_branching`: B(W → eν), B(W → μν), B(W → τν) | [8], Table E.6 (= Table 5.5), without lepton universality, with their correlation | 0.1083 each (ZFITTER, quoted in [8], Sec. 5.2.2) | ratio of own tree-level partial widths |
| `FCCee_W_branching` (Future): the same three | Asimov; statistical 0.13·10⁻⁴, systematic 0.10·10⁻⁴ (e, μ), 0.15·10⁻⁴ (τ), uncorrelated: [9], Table 6 | 0.1083 each | same |

[8] ALEPH, DELPHI, L3, OPAL and the LEP Electroweak Working Group,
Phys. Rept. 532 (2013) 119, arXiv:1302.3415.

[9] M. Selvaggi, J. Eysermans and A. Blondel (eds.), "Prospects in
Electroweak, Higgs and Top physics at FCC", FCC note for the European
Strategy update 2025-2026, doi:10.17181/n2emg-43f06.

Our choices:
- **Reading the paper:** all tables from its LaTeX source and the SM
  histograms of Fig. 5.4 from the PostScript of the figure, by a script; the
  paper tabulates no SM value for the angular bins.
- **Rate and shape separated:** the angular distributions enter only as
  shapes, the rate through the total cross-section, so that no event is
  counted twice. Statistical errors uncorrelated between bins, systematic
  errors fully correlated between bins (as [8] states), nothing between
  the four energies.
- **Threshold left out:** the rates at 161.3 and 172.1 GeV measure the W
  mass, which the pole observable holds.
- **Photon radiation:** the SM value is that of the full calculations; ours
  gives the relative change with the coefficients, taken from our Born-level
  prediction folded with the radiator of initial-state radiation (Kuraev and
  Fadin, Sov. J. Nucl. Phys. 41 (1985) 466, to second order, in the form of
  R.-G. Ping, arXiv:1309.3932) and a Coulomb factor (V. S. Fadin et al.,
  hep-ph/9501214; in on-shell kinematics), the angular bins in energy only.
  Folded, our SM rate is within 0.6% of YFSWW and our SM shape within about
  1% of the figure's except in the most backward bin (1 to 5% low, the effect
  of the neglected boost of the W pair).
- **Theory error of the total rate:** fully correlated between the eight
  energies (an assumption).
- **FCC-ee:** the same errors in the four theory scenarios, no theory
  error, no correlation between the three fractions ([9] gives none).
- **Data model:** one fully correlated systematic per angular distribution
  and no correlation between the five blocks (the paper gives no joint
  covariance); the paper extracted the total rate with SM branching
  fractions.
- **Threshold:** the FCC-ee W-pair rate at 157–163 GeV is not a block of its
  own: it is the measurement behind the projected W mass and width.

## e⁺e⁻ → f f̄ above the Z pole at LEP2 (`AbovePole_ee`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| `LEP2_sigma_qq`, `LEP2_sigma_mumu`, `LEP2_sigma_tautau` (130–207 GeV), `LEP2_AFB_mumu_130_172`, `LEP2_AFB_tautau_130_172` | [8], Table 3.4 (√(s'/s) > 0.85, 4π), stat ⊕ syst; correlations rebuilt from the inputs of [8], App. B | ZFITTER, [8] Table 3.4 | own tree-level calculation, relative change folded with initial-state radiation |
| `LEP2_mumu_cosTheta_shape`, `LEP2_tautau_cosTheta_shape` (183–207 GeV) | [8], Tables 3.8, 3.9, normalized; full correlation matrix from the LaTeX source of [8] | ZFITTER, same tables | same |
| `LEP2_Bhabha_cosTheta` (189–207 GeV, 15 bins, \|cos θ\| < 0.9, acollinearity < 10°) | [8], Tables 3.11, 3.12; full correlation matrix from the LaTeX source of [8] | BHWIDE, same tables | same |
| `ALEPH_LEP2_Rb`, `_Rc`, `_AFBb` | [10] Table 6 and Secs. 5.2–5.4; [11] Tables 23, 25, 27 | ZFITTER, same papers (205, 207 GeV of [11]: see Our choices) | same, with ALEPH's signal definition |
| `DELPHI_LEP2_Rb`, `_AFBb`, `_Rc`, `_AFBc` | [12] Tables 5, 7, 11, 12; [13] Table 12 | ZFITTER, same papers | same |
| `L3_LEP2_Rb`, `_AFBb` | [14] Tables 9, 2, 7 | ZFITTER, same paper | same |
| `OPAL_LEP2_Rb`, `_AFBb`, `_AFBc` | [15] Tables 2, 3, 8, 9; [16] Table 4 | ZFITTER, [15]; for [16] (figure only) our folded value scaled to [15] at 183 and 189 GeV | same |

[10] ALEPH, Eur. Phys. J. C12 (2000) 183, hep-ex/9904011.

[11] ALEPH, Eur. Phys. J. C49 (2007) 411, hep-ex/0609051.

[12] DELPHI, Eur. Phys. J. C60 (2009) 1, arXiv:0901.4461.

[13] DELPHI, Eur. Phys. J. C11 (1999) 383.

[14] L3, Phys. Lett. B485 (2000) 71, hep-ex/0005023.

[15] OPAL, Eur. Phys. J. C16 (2000) 41, hep-ex/0002024.

[16] OPAL, Phys. Lett. B609 (2005) 212, hep-ex/0410034.

Our choices:
- **Correlations of Table 3.4:** [8] prints only the hadronic 12 × 12 matrix;
  we redid the combination from its App. B (six error categories) and use
  the rebuilt correlation with the paper's values and errors (the rebuild
  reproduces the averages, χ² = 163/180 and the hadronic matrix).
- **Rate and shape separated** for μ and τ at 183–207 GeV: the rates from
  Table 3.4, the normalized angular distributions from Tables 3.8, 3.9; the
  forward-backward asymmetries at those energies are not used. No
  cross-covariance between the two combinations is published; it is set to
  zero (an approximation).
- **Heavy flavor from the final papers** of the experiments; the
  preliminary LEP Electroweak Working Group combination (summer 2002) is not
  used. Values that were never published as final (L3 R_b at 192–207 GeV,
  ALEPH A_FB^c) are left out. Linear dependences that a paper quotes of its
  value on assumed R_c, R_b, A_FB^c enter the prediction (at the paper's
  working point), and so do DELPHI 1999's tag responses ([13], Table 12) and
  the σ_b and A_c terms of ALEPH's 183 GeV jet-charge constraint ([10],
  Table 11). ALEPH's 2007 R_b points share a statistical component that
  reproduces the paper's average error.
- **SM values not taken from the papers** (ALEPH R_b at 205, 207 GeV, where the
  printed SM values of [11] do not continue those at lower energies; the points of [16],
  which shows its SM values in a figure): our
  folded value scaled to the experiment's own SM values at other energies.
- **Theory errors** ([8], Sec. 3.2): 0.26% (σ_qq), 0.4% (σ_μμ, σ_ττ), 0.004
  (A_FB, also in the shapes), 2% (Bhabha), each fully correlated between
  energies (an assumption); none for heavy flavor.
- **Photon radiation:** the relative change with the coefficients is taken
  from our Born prediction folded with the leading-log structure functions of
  both beams (the cuts of each measurement applied in the lab).

## W pairs at FCC-ee (`AbovePole_ee`, Future)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| `FCCee_WW_total`: total e⁺e⁻ → W⁺W⁻ cross-section at 240, 345, 365 GeV | Asimov; 10.8, 0.42, 2.7 ab⁻¹ (FCC-ee run plan), 45% efficiency (FCC feasibility report), luminosity 10⁻⁴; theory error 0.07% in S0 only ([3], Table 6, conservative) | own tree-level calculation (off-shell W bosons), folded with initial-state radiation | same calculation |
| `FCCee_WW_angular_{240,345,365}GeV`: averages of our 14 optimal observables in each semileptonic sample (e⁻, e⁺, μ⁻, μ⁺), events with √s′ > 0.85 √s | Asimov; statistical covariance from the SM over the number of events (45% efficiency); theory pattern in S0 only (our estimate, anchored to [3], Table 6) | own tree-level calculation (on-shell W bosons), folded | same |

Our choices:
- **Optimal observables, not bins:** per sample the linear weights (6
  principal components) and the second-order weights of the coefficients
  without interference (8), defined from our calculation at each energy; their
  one-parameter-direction bounds agree with those of the exact unbinned
  likelihood of our calculation to 0.3% at 240 GeV and 0.7% at 365 GeV
  (Δχ² = 4).
- **Only events with little radiation** (√s′ > 0.85 √s, the LEP2 definition
  of non-radiative events, arXiv:1302.3415) in the angular averages; the total
  rate counts all events.
- **No published FCC-ee projection is used:** the numbers of events follow from
  luminosity, efficiency and our cross-section; no estimate of the systematic
  errors of the angular distributions exists (statistics only).

## e⁺e⁻ → Z H at FCC-ee (`AbovePole_ee`, Future, subclass `Higgs`)

One observable, `FCCee_ZH_Higgs`, 22 bins: at √s = 240 and 365 GeV the
inclusive σ(Z H) and σ(Z H) × Br(H → X) for X = b b̄, c c̄, s s̄, g g, τ τ,
μ μ, W W*, Z Z*, γ γ, Z γ, each as a ratio to the SM (Asimov data). Blocks
`eeZH-FCCee0` … `eeZH-FCCee3` (theory scenarios S0–S3).

| Part | Source |
|---|---|
| Experimental errors | "Prospects in electroweak, Higgs and top physics at FCC" (FCC input to the 2026 European Strategy, 2025, DOI 10.17181/n2emg-43f06), Table 2, Z H columns: 240 GeV 0.31, 0.21, 1.6, 120, 0.80, 0.58, 11, 0.80, 2.5, 3.6, 11.8 percent; 365 GeV 0.52, 0.38, 2.9, 350, 2.1, 1.2, 25, 1.8, 8.3, 13, 22 percent (order: Z H, b b̄, c c̄, s s̄, g g, τ τ, μ μ, W W*, Z Z*, γ γ, Z γ). The 365 GeV column holds all 3.12 ab⁻¹ of the run from 340 to 365 GeV; its W W* and Z Z* entries are rescaled in the note from the older design report. Where it overlaps, the FCC Feasibility Study Report (arXiv:2505.00272) agrees (b b̄ 0.21, c c̄ 1.66 percent at 240 GeV). |
| Correlations | The hadronic bins b b̄, c c̄, s s̄, g g at each energy: A. Del Vecchio, J. Eysermans, L. Gouskos, G. Iakovidis, A. Maloizel, G. Marchiori, M. Selvaggi, "Precision Measurements of Higgs Hadronic Decay Modes at the FCC-ee", arXiv:2511.23149, JHEP 04 (2026) 181, Fig. 11 (correlation matrix of the combined fit; its Z H submatrix, two decimals as printed): 240 GeV s s̄–b b̄ 0.08, s s̄–c c̄ 0.06, s s̄–g g 0.02, b b̄–c c̄ 0.08, b b̄–g g 0.02, c c̄–g g 0.04 (+0.02 to +0.08); 365 GeV 0.20, 0.23, 0.05, 0.17, 0.06, 0.09 in the same order (+0.05 to +0.23). Our choice for the rest: the inclusive rate taken as independent of the exclusive channels, the other channels uncorrelated, nothing between the energies. |
| Theory errors | Missing higher orders of the SM predictions of the Higgs partial widths and of e⁺e⁻ → Z H: [3], Table 4 (conservative / aggressive; s s̄ as b b̄; a blank aggressive entry = the conservative value). Propagated by us: one nuisance per partial width and one for production, δμ_X = δσ + δΓ_X − Σ_i Br_i δΓ_i with the weights of the total width of [17] as Br_i; production and the partial widths fully correlated between the energies. S0 conservative, S1 and S2 aggressive, S3 none. No parametric errors. |
| SM prediction | 1 in every bin (ratios to the SM). |
| SMEFT shift | Our own calculation in the {α, m_Z, G_F} scheme at the input point of [17], every coefficient at μ = M_H, b, c, s masses MS-bar at M_H (as in [17]): e⁺e⁻ → Z H at tree level and one loop; the Higgs partial widths at one loop (h → f f̄; h → W W*, Z Z* from the three-body decays h → V f f̄; the loop-induced g g, γ γ, Z γ with the dipoles of t, b, c, s, τ, μ in their loops). Tree level to second order in the coefficients, one-loop terms linear. Coefficients whose only effect is the one-loop shift of the W or Z total width are left out, and so are the CP-odd and the flavor-violating ones. |

Not included: W fusion (e⁺e⁻ → ν ν̄ H) and H → invisible.

## Higgs (`Higgs_LHC`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| Signal strengths μ (production × decay), ATLAS 126 to 140 fb⁻¹ | ATLAS, arXiv:2608.07332 (CERN-EP-2026-228), Fig. 26(a) (central values, total, statistical and systematic errors); correlations: Fig. 29(a) (observed; entries below 0.5% not shown, taken as 0); the four entries of tH alone are not used | μ = 1 | [17] |
| Signal strengths μ, CMS 138 fb⁻¹ | CMS, Rept. Prog. Phys. 89 (2026) 087801, arXiv:2602.18611 (CMS-HIG-21-018), Table of the per production and decay channel fit; correlations: Figure 7 (entries below 0.005 in modulus not shown, taken as 0) | μ = 1 | [17] |
| Signal strengths μ, HL-LHC 3000 fb⁻¹ (ATLAS, CMS) | projection of the above (see "HL-LHC projections") | μ = 1 | [17] |
| Di-Higgs signal strength, ATLAS + CMS Run 2 combination | ATLAS and CMS, Phys. Rev. Lett. 137 (2026) 131803, arXiv:2602.23991 | μ = 1 | [18] |
| Di-Higgs, HL-LHC, two m_HH bins (below/above 350 GeV) | ATLAS and CMS, arXiv:2504.00672 (Table 2, scenario S2): κ_λ = 1 +0.31/−0.27, single minimum; see [18a] | μ = 1 per bin | [18] |

[17] This work: our own calculation of the production
cross sections at 13 TeV (gluon fusion, vector-boson fusion, W H, Z H with
its gluon-fusion part, t t̄ h), of the decay widths and of the total width,
in the {α, m_Z, G_F} scheme; tree level, and one loop for the loop-induced
processes (g g → h, h → g g, γγ, Zγ, g g → Z H); the tree-level C_HG term of
g g → h and h → g g, and so of the total width, carries the NLO QCD correction
relative to the SM amplitude and the top decoupling of the coefficient, a
factor 0.914 on its amplitude (physics notes, Section 6.3); linear and quadratic in
the Wilson coefficients (amplitude linear, squared exactly, except the
external W mass of W H, which is expanded at the level of the rate; the signal
strength truncated at second order; vector-boson fusion, h → W W*, Z Z* and
g g → Z H linear only); CP-even coefficients only. Parton densities of
vector-boson fusion, W H, Z H and t t̄ h: NNPDF2.3 at LO with QED corrections
(R. D. Ball et al., Nucl. Phys. B 877 (2013) 290, arXiv:1308.0598; the LO set:
S. Carrazza, S. Forte and J. Rojo, arXiv:1311.5887), read with
ManeParse (D. B. Clark, E. Godat and F. I. Olness, Comput. Phys. Commun. 216
(2017) 126, arXiv:1605.08012). Checked against MG5_aMC
with SMEFTsim (arXiv:2012.11343) where compared, and the t t̄ h integrals with
the VEGAS algorithm of the Cuba library (T. Hahn, Comput. Phys. Commun. 168
(2005) 78, hep-ph/0404043). Production modes weighted
with fixed SM reference values: the 13 TeV cross sections of gluon fusion
(48.61 pb), VBF (3.766), W H (1.358) and Z H (0.880 pb) at m_H = 125.09 GeV
from the HL/HE-LHC Higgs report, CERN Yellow Rep. Monogr. 7 (2019) 221,
arXiv:1902.00134, Tables 2, 4, 5, 10; t t̄ h (0.5065 pb) and b b̄ H
(0.488 pb, added to gluon fusion) from the LHC Higgs Cross Section WG,
arXiv:1610.07922, Tables 229 and 245; the branching ratios from its Tables
174–178 (m_H = 125.1 GeV except c c̄ at 125.09 and μ μ, Z γ at 125.0 GeV).
Quark masses: b, c, s are
the MS-bar masses at m_H, m̄_b = 2.7956, m̄_c = 0.6182, m̄_s = 0.05275 GeV
(four-loop running and three-loop decoupling from the PDG 2025 inputs
m̄_b(m̄_b) = 4.183, m̄_c(m̄_c) = 1.273, m̄_s(2 GeV) = 0.0935 GeV with
α_s(m_Z) = 0.1177; checked against RunDec, F. Herren and M. Steinhauser,
Comput. Phys. Commun. 224 (2018) 333, arXiv:1703.03751), in h → b b̄, c c̄,
s s̄ and in the quark loops of g g → h, h → g g, γγ, Zγ (in the loops a
convention); τ, μ and the top on-shell.
The total width has ten modes: these nine branching ratios as weights
and h → s s̄ with the weight
Br(b b̄) Γ(s s̄)/Γ(b b̄) = 2.108 × 10⁻⁴ of our one-loop widths of the two
modes.

[18] Our own calculation of gluon-fusion Higgs-pair production at leading
order (one top loop), linear and quadratic in the Wilson coefficients
(amplitude linear, squared exactly); production only; NNPDF3.1 LO
(arXiv:1706.00428), read with ManeParse (arXiv:1605.08012),
μ_R = μ_F = m_HH/2; the top chromo-dipole renormalized in MS-bar at
μ_EFT = 250 GeV. Checked at fixed points against FormCalc with the SmeftFR
Feynman rules and against MG5_aMC with SMEFT@NLO.

[18a] The experiments publish no HL-LHC di-Higgs projection in bins of m_HH.
Our block is a stand-in with two bins, calibrated with the prediction [18]
to the published combined interval of the self-coupling modifier
(κ_λ − 1 = −0.469 C_H for Λ = 1 TeV): the error of the bin above 350 GeV
(19.3%) is fitted so that both endpoints are reproduced; the error of the
bin below 350 GeV (300%) is a convention that removes the second minimum of
the quadratic prediction, as in the published projection. Between 150% and
1000% the C_H interval (other coefficients zero) moves by at most 2% at 68%
CL and 6% at 95% CL; the bounds on other
coefficients change by up to about 10%, so they should be read as an
assumption of this stand-in. Both are effective total errors: the published
interval already includes the systematic and theory uncertainties of
scenario S2. The calibration uses the prediction with its quadratic terms;
with the linear truncation (Maeli's default) the
block alone gives C_H in [−0.613, 0.613] at Δχ² = 1 (κ_λ in [0.71, 1.29])
instead of [−0.660, 0.577].

Our choices:
- **Di-Higgs, Run 2:** the combination quotes μ_HH = 0.8 +0.7/−0.6 (stat)
  +0.4/−0.2 (theory) ±0.3 (exp); we use 0.8 with the mean of each pair. The
  signal strength includes vector-boson fusion (5% of the SM rate); the
  prediction is gluon fusion only.
- **Signal-strength errors:** the published central value with the
  ± errors symmetrized to their mean; the published correlation matrices,
  every printed entry read from the text layer of the two figures.
  bbH is counted with ggF; the predictions are those of t t̄ H alone, and the
  four ATLAS entries of tH alone (b b̄, W W*, ττ, γγ) are left out, which means
  that tH is free in the fit to the data. The cells of t t̄ H + tH together (ATLAS Z Z*, CMS) are
  described by t t̄ H.
- **SM-prediction uncertainty of the ATLAS cells:** the ATLAS cells are cross sections times branching ratios divided
  by the central SM prediction, and such a measurement does not contain the
  normalization uncertainty of the prediction (QCD scales, PDF + α_s,
  branching ratios), which ATLAS quotes with the prediction (Table 4, last
  column). It is added as the theory error of each cell: Table 4's value,
  symmetrized and relative to the prediction (2.2% to 10.2%), with
  correlations from the production uncertainty of each mode (Table 2, fully
  correlated across decays) and the branching-ratio uncertainty of each
  decay (Table 3; c c̄, 5.4%, from Table 4, because Table 3 gives one digit;
  fully correlated across production modes), weighted by the modes' shares of
  the SM rate (Table 2). In the HL-LHC projection these theory errors
  are halved. The CMS cells are signal strengths whose fit
  contains these uncertainties: nothing is added. Not modeled: correlations
  between the branching-ratio uncertainties of different decays, and between
  the ATLAS and CMS theory uncertainties.
- **Blocks:** the single-Higgs and the di-Higgs blocks are added as
  independent; no covariance between them is published.

## Top quark (`Top_LHC`)

| Dataset | Data | SM prediction | SMEFT shift |
|---|---|---|---|
| tt̄: m_tt̄ (absolute), \|y_tt̄\| and cos θ* (normalized), CMS 137 fb⁻¹ | CMS, Phys. Rev. D 104 (2021) 092013, arXiv:2108.02803 (CMS-TOP-20-001), parton level; values and total covariances from HEPData (ins1901295, DOI 10.17182/hepdata.102956.v1) | MATRIX NNLO QCD [19] as shown in arXiv:2108.02803 Fig. 19 (read from the vector figures of the CMS public-results page: the marker of the upper panel, the relative error from the ratio panel), normalized to the sum of the bins for the two shapes; LO SM for `SMPredictions -> "OrderMatched"`: this work | this work: complete tree level (QCD, electroweak and photon-initiated; scale m_t, PDFs NNPDF3.1, arXiv:1706.00428, with the LUXqed photon, arXiv:1712.07053; the QCD part and the one-loop terms of the four-heavy-quark operators: the kernels of the calculation of [20]; see the physics notes, Section 4.3); with `BSMKFactorLift -> True` (and `SMPredictions -> "Best"`) the shift of each absolute bin times MATRIX/LO of that bin, for the two shapes before the normalization |
| tt̄, HL-LHC 3000 fb⁻¹ | projection of the above | as above | as above |
| Four-top, CMS 138 fb⁻¹ and ATLAS 140 fb⁻¹ (one observable, two bins) | CMS, JHEP 11 (2026) 244, arXiv:2606.30862 (CMS-TOP-24-008), Sect. 3.6, Eq. (1); ATLAS, Eur. Phys. J. C 83 (2023) 496, arXiv:2303.15061 (erratum Eur. Phys. J. C 84 (2024) 156: cross section unchanged) | 13.4 ± 1.4 fb [21], the same prediction for both bins (its error fully correlated) | this work: tree level (all graphs, QCD and electroweak, the initial states g g and q q̄ for u, d, s, c, b: all quark and gluon initial states for flavor-diagonal coefficients (photon-initiated ones not included); only m_t non-zero, scale 2 m_t, NNPDF3.1), the leading-order shift added as is; the four-heavy-top terms agree with [22] |
| Four-top, HL-LHC 3000 fb⁻¹ | projection of the above | as above | as above |
| tt̄bb̄, CMS, all top decays: dilepton and lepton+jets 2016 (35.9 fb⁻¹), all-jet 2016 (35.9 fb⁻¹), dilepton 2017 (41.5 fb⁻¹) | CMS, JHEP 07 (2020) 125, arXiv:2003.06467 (CMS-TOP-18-002), Table 4; Phys. Lett. B 803 (2020) 135285, arXiv:1909.05306 (CMS-TOP-18-011); Phys. Lett. B 820 (2021) 136565, arXiv:2012.09225 (CMS-TOP-20-003) | MG5_aMC@NLO (five flavors, tt̄ + up to two jets at NLO, FxFx) as quoted in each paper for that number | this work: tree level (QCD and electroweak, stable tops, massless b quarks with the paper's cuts on the two additional b quarks, scale 2 m_t, NNPDF3.1), minus the resonant tt̄Z (Z → bb̄) term, which the measurements subtract as background; entered as ratios to the LO SM times the quoted SM prediction, so that the SMEFT part contains the K-factor of the SM, about 4 (the leading-order rate moves by 56% when the scale changes from 2 m_t to m_t, the ratios by 3 to 30%) |
| tt̄bb̄, HL-LHC 3000 fb⁻¹ | projection of the three 2016 numbers | as above | as above |
| Single top, t channel: σ(tq), σ(t̄q) of ATLAS 140 fb⁻¹ and CMS 35.9 fb⁻¹ at 13 TeV; the normalized parton-level \|y\| of t and t̄ (ATLAS) and of t + t̄ (CMS); σ(tq), σ(t̄q) at 5.02 TeV; the ATLAS+CMS combination at 7 and 8 TeV | ATLAS, JHEP 05 (2024) 305 (erratum JHEP 06 (2025) 024), arXiv:2403.02126 (HEPData ins2764820); ATLAS, JHEP 05 (2026) 174, arXiv:2601.04938 (HEPData ins3098996); CMS, Phys. Lett. B 800 (2020) 135042, arXiv:1812.10514; CMS, Eur. Phys. J. C 80 (2020) 370, arXiv:1907.08330 (HEPData ins1744604, Tables 27, 28); ATLAS, Phys. Lett. B 854 (2024) 138726, arXiv:2310.01518; CMS, JHEP 08 (2026) 223, arXiv:2603.13592 (abstract; correlation from HEPData ins3129475); ATLAS and CMS, JHEP 05 (2019) 088, arXiv:1902.07158 | MCFM NNLO as quoted in arXiv:2403.02126 (13 TeV) and arXiv:2310.01518 (5.02 TeV); HATHOR NLO as quoted in arXiv:1902.07158 (7, 8 TeV); the ATLAS shapes: MCFM NNLO from HEPData; the CMS shape: this work (LO) | this work: tree level (QCD and electroweak, only m_t non-zero, scale m_t, NNPDF3.1), the leading-order shift added as is for the rates; for the shapes the relative change of the normalized bin |
| Single top, s channel and tW: ATLAS 140 fb⁻¹ s channel at 13 TeV; tW of ATLAS 140 fb⁻¹, CMS 138 fb⁻¹ (e μ) and 36 fb⁻¹ (one lepton) at 13 TeV and CMS 34.7 fb⁻¹ at 13.6 TeV; the ATLAS+CMS combinations at 7, 8 TeV | ATLAS, arXiv:2610.11465 (preprint); ATLAS, Phys. Rev. D 110 (2024) 072010, arXiv:2407.15594; CMS, JHEP 07 (2023) 046, arXiv:2208.00924 (HEPData ins2129461); CMS, JHEP 11 (2021) 111, arXiv:2109.01706 (HEPData ins1917152); CMS, JHEP 01 (2025) 107, arXiv:2409.06444 (HEPData ins2827552); arXiv:1902.07158 | s channel: NNLO [23] as quoted in arXiv:2610.11465 (13 TeV), NLO+NNLL as quoted in arXiv:1902.07158 (8 TeV); tW: 79.3 pb [24] as quoted in arXiv:2407.15594 for all three 13 TeV measurements, 87.9 pb as quoted in arXiv:2409.06444 (13.6 TeV), NLO+NNLL as quoted in arXiv:1902.07158 (7, 8 TeV) | this work, as above; tW includes γ b → t W |
| W helicity fractions F₀, F_L: ATLAS 139 fb⁻¹ dilepton at 13 TeV; the ATLAS+CMS combination at 8 TeV | ATLAS, Phys. Lett. B 843 (2023) 137829, arXiv:2209.14903 (total covariance of its results table); ATLAS and CMS, JHEP 08 (2020) 051, arXiv:2005.03799 | NNLO QCD [25] as quoted in both papers | this work: tree level, the W on its mass shell |
| Single top, HL-LHC 3000 fb⁻¹ | projection of the 13 TeV measurements above (seven observables) | as above | as above |

[19] S. Catani et al., Phys. Rev. D 99 (2019) 051501, arXiv:1901.04005;
JHEP 07 (2019) 100, arXiv:1906.06535.

[20] U. Haisch and B. A. Stefanek, arXiv:2608.10064.

[21] M. van Beekveld, A. Kulesza and L. M. Valero, Phys. Rev. Lett. 131
(2023) 211901, arXiv:2212.03259v1, Eq. (21): 13.37 +1.04/−1.78 fb at
NLO(QCD+EW)+NLL′. Version 2 updates figures and tables; Maeli keeps the value
of version 1.

[22] S. Di Noi, H. El Faham, R. Gröber, M. Vitti and E. Vryonidou,
JHEP 01 (2026) 025, arXiv:2507.01137, Table 3 (LO; the five
four-heavy-top operators; basis map from arXiv:1802.07237);
our terms, each divided by our LO SM
rate (6.593 fb), agree with theirs divided by 6.754 fb within 0.2–1.9% (all
20 terms; linear 0.9–1.6%, diagonal 0.8–1.0%). Our
shift is computed at the LO SM of 6.593 fb and added as is;
`BSMKFactorLift -> True` (with the default `SMPredictions -> "Best"`)
rescales it by 13.4/6.593.

[23] Z. L. Liu and J. Gao, Phys. Rev. D 98 (2018) 071501, arXiv:1807.03835.

[24] N. Kidonakis and N. Yamanaka, JHEP 05 (2021) 278, arXiv:2102.11300.

[25] A. Czarnecki, J. G. Körner and J. H. Piclum, Phys. Rev. D 81 (2010)
111503, arXiv:1005.2625.

Our choices:
- **Four-top errors:** the quoted central value with each ± error
  symmetrized to its mean (also for the SM theory error): CMS 18.9 ± 3.6
  ± 2.3 fb, ATLAS 22.5 ± 4.5 ± 4.0 fb; experimental errors uncorrelated
  between the experiments. CMS-TOP-24-008 re-analyzes the 138 fb⁻¹ of
  arXiv:2305.13439 (17.7 fb), which is therefore not used as well.
- **Single top:** each process and energy has one SM prediction. For tW at
  13 TeV it is the 79.3 pb quoted by ATLAS, also for the two CMS papers, which
  quote 71.7 pb. Asymmetric errors are symmetrized.
  Measurements that share one SM prediction are one observable, so that
  its theory error is correlated between them; their experimental errors are
  taken as uncorrelated.
  The experimental correlation of σ(tq) and σ(t̄q) follows from the published
  error of their ratio R_t where no correlation is printed. Their theory
  correlation follows from the error of R_t that the paper of the prediction
  gives (at 5.02 TeV printed, at 13 TeV read from the band of its figure).
  The ATLAS normalized |y| shapes are used without their last
  bin, as in ATLAS's own fit. The SM error of the CMS shape is 2.72% per bin,
  the largest LO → NNLO change of the ATLAS t + t̄ shape.
  The 7 and 8 TeV combinations enter with their published total errors:
  experimental errors uncorrelated between the energies (none is published; an
  approximation), theory errors fully correlated (as in arXiv:1902.07158,
  Sect. 5.2). There is no correlation between processes, and the
  systematic errors of the CMS tW lepton+jets measurement are uncorrelated with
  those of e μ. The tZq measurements are not used (on their own they bound the
  coefficients only at 0.2–1.1 TeV).
- **tt̄bb̄:** the same symmetrization (all-jet systematic +1.6/−1.3 pb → 1.45
  pb); experimental errors uncorrelated between the four numbers (none
  published); the theory errors of the four predictions taken as fully correlated (an assumption).

## Running (`HiScale`, `MaeliEvolve`, `MaeliChangeBasis`)

- One- and two-loop anomalous dimensions of the dimension-six coefficients,
  and the map between the basis of that paper and the Warsaw basis:
  JHEP 09 (2026) 106, arXiv:2601.19974v2 (its ancillary files).
- Running of the SM couplings along which they are integrated: the gauge
  couplings at four loops, the Yukawa matrices and the quartic coupling at
  three loops from RGBeta (A. E. Thomsen, Eur. Phys. J. C 81 (2021) 408,
  arXiv:2101.08265), with the QCD terms of higher order from DsixTools
  (J. Fuentes-Martín, P. Ruiz-Femenía, A. Vicente and J. Virto,
  Eur. Phys. J. C 81 (2021) 167, arXiv:2010.16341).
- SM input values at m_Z and the names of the coefficients: DsixTools 2.1.
- The numerical evolution between 10 GeV and 5·10¹⁹ GeV is our own calculation.

## HL-LHC projections

All HL-LHC projections built from a Run-2 measurement use one rule: the
central value is the SM prediction (Asimov data); the statistical error is
scaled by √(L/3000 fb⁻¹), with L the luminosity of the measurement; the
systematic error is halved; the theory error is unchanged, except for the
ATLAS Higgs signal strengths (below). The experiments' own projections use
other rules, for example their scenario S2. For the two
normalized tt̄ distributions the rule is applied to the absolute
distributions, and the covariance is then normalized (so that the bins still
sum to one). This applies to
tt̄ (L = 137 fb⁻¹), four-top (138 and 140 fb⁻¹), tt̄bb̄ (35.9 fb⁻¹, the three
2016 numbers only), the single-top rates and W helicity fractions (the
luminosity of each measurement) and the
Higgs signal strengths of CMS (138 fb⁻¹) and ATLAS (140 fb⁻¹, with the
statistical and systematic errors of its Fig. 26(a)). The
theory errors of the ATLAS signal strengths are halved too (see
"SM-prediction uncertainty of the ATLAS cells"). The di-Higgs
HL-LHC block is described in [18a]. The normalized single-top |y| distributions have
nearly singular covariances; their whole covariance is scaled by
f² L/3000 + (1 − f²)/4, with f² the mean squared statistical fraction.
