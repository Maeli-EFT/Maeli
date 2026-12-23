(* ============================================================
   Datasets/Future/ZandWpole_ee/FCCee.m -- FCC-ee Z+W-pole scenarios
     S0 = conservative SM-prediction + conservative extraction theory errors
     S1 = aggressive   SM-prediction + conservative extraction (default;
          A_e and Gamma_W, which have no extraction estimate, keep the
          conservative SM-prediction error)
     S2 = aggressive   SM-prediction + aggressive   extraction
     S3 = exp uncertainties only (and, only here, the angular ratios Z8)
   (experiment keys FCCeeN = SN).
   Theory errors from arXiv:2609.18607, each the SM-prediction and
   pseudo-observable extraction errors in quadrature. The list
   FCCeeThErr2025 at the end holds other theory errors for S1 and S2, made
   with the prescription of arXiv:2507.03073v2, Appendix A.
   A_e and A_tau (Z3) come from tau polarization alone.
   ------------------------------------------------------------
   Reference (exp projections): absolute errors of GamZ, SigmaZ, Rb, MW,
   GamW from the FCC Feasibility Study Report, arXiv:2505.00272v1, Table 2;
   the other ratios and the asymmetries from the FCC note for the 2026
   European Strategy (DOI 10.17181/n2emg-43f06), Table 5 (A_e from the
   polarized tau forward-backward asymmetry, A_tau from the mean tau
   polarization, the combined rows not used).
   ------------------------------------------------------------
   All blocks tagged Era=Future, Class=ZandWpole_ee.
   The option EWPOTheory of GetObservables (default S1, the key "FCCee1")
   selects which of these blocks are returned.
   ------------------------------------------------------------
   No A_mu, A_b, A_c, A_s: FCC-ee has no longitudinal beam polarization,
   so unlike SLD it cannot measure A_LR / A_LR^FB. These A_f would be
   A_FB^{0,f} / ((3/4) A_e), i.e.
   derived from the A_FB (Z1, Z2, Z5) and A_e already in the fit, and
   entering them again double-counts. A_e and A_tau ARE measured, via
   tau polarization, and form Z3 -- uncorrelated, like the LEP
   tau-polarization pair (ZUC-LEP), since both come from the same
   P_tau fit rather than SLD's polarized beam.
   ============================================================ *)

(* Use LEP correlations as prior: the matrices corrZ1LEP (Janot and
   Jadach, arXiv:1912.02067, Table B.13) and corrZ2LEP (hep-ex/0509008,
   Table 5.11) from Datasets/Current/ZandWpole_ee/LEP.m,
   copied here as literals so the Future tree loads on its own
   (loadEras = {"Future"}). Not linked: editing LEP.m does not change
   these. *)

(* Z1: GamZ, SigmaZ, Re, Rmu, Rtau, AeFB, AmuFB, AtauFB *)
corrZ1FCCee = {
  { 1.    , -0.3249, -0.0110,  0.0079,  0.0059,  0.0071,  0.0020,  0.0013},
  {-0.3249,  1.    ,  0.1138,  0.1391,  0.0987,  0.0015,  0.0035,  0.0018},
  {-0.0110,  0.1138,  1.    ,  0.0694,  0.0464, -0.3704,  0.0197,  0.0132},
  { 0.0079,  0.1391,  0.0694,  1.    ,  0.0696,  0.0013,  0.0121, -0.0030},
  { 0.0059,  0.0987,  0.0464,  0.0696,  1.    ,  0.0029,  0.0012,  0.0093},
  { 0.0071,  0.0015, -0.3704,  0.0013,  0.0029,  1.    , -0.0242, -0.0202},
  { 0.0020,  0.0035,  0.0197,  0.0121,  0.0012, -0.0242,  1.    ,  0.0464},
  { 0.0013,  0.0018,  0.0132, -0.0030,  0.0093, -0.0202,  0.0464,  1.    }};

(* Z2: Rb, Rc, AbFB, AcFB *)
corrZ2FCCee = {
  { 1.  , -0.18, -0.10,  0.07},
  {-0.18,  1.  ,  0.04, -0.06},
  {-0.10,  0.04,  1.  ,  0.15},
  { 0.07, -0.06,  0.15,  1.  }};

(* Z8: the Z-pole angular ratios R_ee^i, R_emu^i of
   arXiv:2501.05508 (observable Zpole_Rel_angular_ratios, 40 bins; its files
   are generated, see their headers). Only in S3 (FCCee3): no theory or
   detector uncertainty has been estimated for them, so they have no place
   in a scenario with theory errors. S3 therefore has 7 blocks / 19
   observables, S0-S2 have 6 / 18. Same events as AeFB, AmuFB
   (and partly Re, Rmu), treated as independent of Z1. To leave the ratios
   out: GetObservables["Future", "ZandWpole_ee", {"Z_pole", "W_pole"}, ...]. *)
BuildFCCeeDataset[expt_String] := Join[{
  <| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z1-" <> expt,
     "Observables" -> {"GamZ", "SigmaZ", "Re", "Rmu", "Rtau", "AeFB", "AmuFB", "AtauFB"},
     "Experiment" -> expt, "CorrMat" -> corrZ1FCCee |>,
  <| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z2-" <> expt,
     "Observables" -> {"Rb", "Rc", "AbFB", "AcFB"},
     "Experiment" -> expt, "CorrMat" -> corrZ2FCCee |>,
  <| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z3-" <> expt,
     "Observables" -> {"AeLR", "AtauLR"}, "Experiment" -> expt |>,
  <| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z5-" <> expt,
     "Observables" -> {"AsFB"}, "Experiment" -> expt |>,
  <| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z7-" <> expt,
     "Observables" -> {"Rs"}, "Experiment" -> expt |>,
  <| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "W_pole",
     "Subclasses" -> {"W_pole"}, "Name" -> "WUC-" <> expt,
     "Observables" -> {"MW", "GamW"}, "Experiment" -> expt |>
  },
  If[StringEndsQ[expt, "3"],
    {<| "Era" -> "Future", "Class" -> "ZandWpole_ee", "Subclass" -> "angular_ratios",
        "Subclasses" -> {"angular_ratios"}, "Name" -> "Z8-" <> expt,
        "Observables" -> {"Zpole_Rel_angular_ratios"}, "Experiment" -> expt |>},
    {}]];

(* The future Z/W-pole blocks of each scenario: GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "SN"]
   (N = 0 | 1 | 2 | 3). *)
Scan[(DatasetRegistry["FCCee" <> #] = BuildFCCeeDataset["FCCee" <> #]) &, {"0", "1", "2", "3"}];

(* Other theory errors for the FCC-ee scenarios 1 and 2: absolute errors made
   with the prescription of arXiv:2507.03073v2, Appendix A (S1 = aggressive
   SM-prediction error + conservative extraction errors, S2 = aggressive
   SM-prediction error only; it has no S0). Its Table I gives rounded
   relative total errors (with the experimental ones), so the values here
   agree with it only within the rounding; R_s, absent there, rescales the
   R_c error by 0.21984/0.1722. To use them:
     BuildLikelihood[..., DataOverrides -> FCCeeThErr2025]
   (Join it with any other DataOverrides rules). Only theory errors: A_e and
   A_tau keep their tau-polarization measurement errors. Values {S1, S2}. *)
FCCeeThErr2025 = Flatten[KeyValueMap[
  Function[{obs, v}, Table[
    {obs, "Measurements", s[[1]], "ThErr"} -> {v[[s[[2]]]]},
    {s, {{"FCCee1", 1}, {"FCCee2", 2}}}]],
  <|"GamZ" -> {0.0000364, 0.000016}, "SigmaZ" -> {0.0016093, 0.0003},
    "Re" -> {0.0004504, 0.0002}, "Rmu" -> {0.0004504, 0.0002}, "Rtau" -> {0.0004504, 0.0002},
    "AeFB" -> {0.00002, 7.581*^-7}, "AmuFB" -> {0.00002, 7.581*^-7}, "AtauFB" -> {0.00002, 7.581*^-7},
    "Rb" -> {0.0000433, 3.5*^-6}, "Rc" -> {0.0001722, 2.*^-6},
    "AbFB" -> {0.0000902, 3.42*^-6}, "AcFB" -> {0.0000651, 2.468*^-6},
    "AeLR" -> {0.0001284, 4.87*^-6}, "AtauLR" -> {0.0001284, 4.87*^-6},
    "AsFB" -> {0.0000902, 3.4*^-6},
    "Rs" -> {1.722*^-4*0.21984/0.1722, 2.*^-6*0.21984/0.1722},
    "MW" -> {0.0003162, 0.0001}, "GamW" -> {0., 0.}|>]];
