(* ============================================================
   Observables/Future/Higgs_LHC/HH/HLLHC_diHiggs_14TeV.m
   HL-LHC di-Higgs projection, ATLAS + CMS, two m_HH bins.
   Generated file -- do not edit by hand.
   SMEFT prediction (BSMtheory/): Maeli's own leading-order calculation of
   g g -> H H (one top loop), amplitude linear in the Wilson coefficients
   and squared exactly, hence LINEAR + QUADRATIC terms (the quadratic ones
   matter away from the SM point); production only. NNPDF3.1 LO, mu_R = mu_F =
   m_HH/2; chromo-dipole in MS-bar at mu_EFT = 250 GeV (= "Scale").
   Convention: T = SM + Shift, additive, in units of the SM (signal
   strength); WCs dimensionless (Lambda = 1 TeV implicit).
   ------------------------------------------------------------
   Reference: arXiv:2504.00672 (ATLAS and CMS, HL-LHC projections for the European
     Strategy update), Table 2: 3 ab^-1 per experiment, scenario S2,
     kappa_lambda = 1 +0.31/-0.27 at 68%, single minimum.
     Bins: 1 = m_HH < 350 GeV, 2 = m_HH > 350 GeV, signal strength per bin.
     A stand-in calibrated to that interval with our own theory (C_H only, the other
     coefficients at zero): the error of bin 2 is fitted to the two published
     endpoints; the error of bin 1 (300%) is a convention that removes the second
     minimum (the C_H interval hardly depends on it between 150% and 1000%; the
     constraints on other coefficients do, by up to ~10%). Both are effective total
     errors (the S2 systematics are in the published interval).
   ============================================================ *)

RegisterObs["HLLHC_diHiggs_14TeV", <|
  "Label"        -> "HLLHC_diHiggs_14TeV",
  "Class"        -> "Higgs_LHC",
  "Subclass"     -> "HH",
  "Subclasses"   -> {"HH"},
  "NBins"        -> 2,
  "BinLabels"    -> {"\!\(\*SubscriptBox[\(\[Mu]\), \(HH\)]\)(HL-LHC, \!\(\*SubscriptBox[\(m\), \(HH\)]\)<350)", "\!\(\*SubscriptBox[\(\[Mu]\), \(HH\)]\)(HL-LHC, \!\(\*SubscriptBox[\(m\), \(HH\)]\)>350)"},
  "SMValue"      -> <|
    "LO"   -> {1., 1.},
    "best" -> {1., 1.}
  |>,
  "Scale"        -> {250., 250.},
  "BSMShift"     -> Lookup[BSMShiftTable, "HLLHC_diHiggs_14TeV", <|"LO" -> <|"Linear" -> ConstantArray[0, 2], "Quadratic" -> ConstantArray[0, 2]|>|>],
  "StatCorrMat"  -> {{1., 0.}, {0., 1.}},
  "SystCorrMat"  -> {{1., 0.}, {0., 1.}},
  "ThCorrMat"    -> {{1., 0.}, {0., 1.}},
  "Measurements" -> <|
    "HLLHC" -> <|
      "Central" -> {1., 1.},
      "StatErr" -> {3., 0.19347389734442277},
      "SystErr" -> {0., 0.},
      "ThErr"   -> {0., 0.}
    |>
  |>
|>];
