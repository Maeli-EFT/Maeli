(* ============================================================
   Observables/Future/AbovePole_ee/tt_threshold/FCCee_tt_threshold.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive.
   ------------------------------------------------------------
   The FCC-ee scan of the top-pair production threshold, as a joint
   measurement of two SM inputs (Asimov data at the PDG 2025 point of the
   Z/W-pole tree):
     bin 1: m_t^pole [GeV]        bin 2: alpha_s(mZ)
   Reference:
     Scan and statistical model: M. Defranchis, J. de Blas, A. Mehta,
       M. Selvaggi, M. Vos, arXiv:2503.18713, JHEP 11 (2025) 020 (Appendix B,
       Table 3). Ten points 0.5 GeV apart starting 3 GeV below 2 m_t^PS,
       41 fb^-1 each (410 fb^-1); statistical error 1.2 sqrt(sigma/L);
       luminosity 0.1% (uncorrelated) + 0.05% (correlated); beam energy
       5 + 2.5 MeV; beam-energy spread 1% + 0.5%.
     Cross section: QQbar_threshold 2.2.1, M. Beneke, Y. Kiyo, A. Maier,
       J. Piclum, arXiv:1605.03010, with arXiv:1711.10429. N3LO
       non-relativistic QCD with leading-log initial-state radiation,
       mu = 80 GeV, mu_w = 350 GeV, smeared with a Gaussian beam-energy
       spread of 0.184% per beam.
     Profiled: the top width (free), the top Yukawa coupling (3% prior) and
       22 machine nuisances. NO alpha_s prior: the block measures alpha_s.
     Slopes: symmetric variations of 10 MeV (m_t), 20 MeV (Gamma_t),
       5e-5 (alpha_s) and 1% (y_t); changing them to steps of 30 MeV,
       50 MeV, 1e-4 and 3% moves each slope column by at most 0.1% of its
       largest value (0.6% at one point for m_t) and the information
       matrix by 0.11%.
     Pole mass: the scan measures the PS mass m_t^PS(mu_f = 20 GeV). Here
       m_t^pole = m_t^PS + S(alpha_s), the static PS relation through
       O(alpha_s^4) (five massless flavors, mu_R = 91.188 GeV; M. Beneke,
       hep-ph/9804241, and higher orders): S = 1.7546 GeV, dS/d alpha_s =
       25.447 GeV. The "pole mass" of this block is DEFINED by this
       fixed-order relation. In (m_t^PS, alpha_s) the errors are 13.02 MeV
       and 5.052e-04 with correlation 0.873; 6.35 MeV at fixed alpha_s.
     Theory error: 25 MeV on the mass in S0 and S1 (arXiv:2609.18607,
       Table 8, conservative column); none in S2 and S3.
   Limits:
     - No SMEFT dependence: an SM-like top Yukawa coupling and width.
     - Constrains SMP["dmt"] and SMP["dalphas"], so it acts only in builds
       with "ParametricSM"; otherwise its chi^2 is identically 0.
     - No uncertainty is assigned to the PS-to-pole conversion.
     - The scan is not part of the prior sets (SMInputPriorsFCCee has the
       HL-LHC top mass); do not add a threshold-scan prior on top of it.
     - Check against Table 3 of arXiv:2503.18713 at that paper's settings:
       the totals and the statistical, y_t and alpha_s rows are reproduced;
       for two small beam-energy-spread rows on Gamma_t we find 0.71 and
       0.82 MeV (0.8 and 1.1 MeV there).
   Acknowledgment: the scan driver and the fit are adapted from an
     implementation of this statistical model by A. Valenti.
   ============================================================ *)

RegisterObs["FCCee_tt_threshold", <|
  "Label"        -> "FCCee_tt_threshold",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "tt_threshold",
  "Subclasses"   -> {"tt_threshold"},
  "NBins"        -> 2,
  "BinLabels"    -> {"mt_pole [GeV]", "alphas(mZ)"},
  "SMValue"      -> <|"LO" -> {172.56, 0.1177}, "NLO" -> {172.56, 0.1177}, "best" -> {172.56, 0.1177}|>,
  "Scale"        -> {341.6, 341.6},
  (* no SMEFT dependence *)
  "BSMShift"     -> <|"LO" -> <|"Linear" -> {0, 0}, "Quadratic" -> {0, 0}|>|>,
  "CorrMat"      -> {{1., 0.9673381459388547}, {0.9673381459388547, 1.}},
  "ThCorrMat"    -> {{1., 0.}, {0., 1.}},
  "Measurements" -> <|
    "FCCee3" -> <|"Central" -> {172.56, 0.1177}, "ExpErr" -> {0.025044361992100948, 0.0005052055321021646}|>,
    "FCCee2" -> <|"Central" -> {172.56, 0.1177}, "ExpErr" -> {0.025044361992100948, 0.0005052055321021646}|>,
    "FCCee1" -> <|"Central" -> {172.56, 0.1177}, "ExpErr" -> {0.025044361992100948, 0.0005052055321021646}, "ThErr" -> {0.025, 0.}|>,
    "FCCee0" -> <|"Central" -> {172.56, 0.1177}, "ExpErr" -> {0.025044361992100948, 0.0005052055321021646}, "ThErr" -> {0.025, 0.}|>
  |>
|>];
