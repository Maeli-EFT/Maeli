(* ============================================================
   Observables/Current/Higgs_LHC/HH/LHC_diHiggs_runII.m
   Di-Higgs signal strength, ATLAS + CMS Run 2 combination.
   Generated file -- do not edit by hand.
   SMEFT prediction (BSMtheory/): Maeli's own leading-order calculation of
   g g -> H H (one top loop), amplitude linear in the Wilson coefficients
   and squared exactly, hence LINEAR + QUADRATIC terms (the quadratic ones
   matter away from the SM point); production only. NNPDF3.1 LO, mu_R = mu_F =
   m_HH/2; chromo-dipole in MS-bar at mu_EFT = 250 GeV (= "Scale").
   Convention: T = SM + Shift, additive, in units of the SM (signal
   strength); WCs dimensionless (Lambda = 1 TeV implicit).
   ------------------------------------------------------------
   Reference: arXiv:2602.23991
     DOI: 10.1103/27s7-2frt
     Phys. Rev. Lett. 137 (2026) 131803
     ATLAS + CMS, HH signal strength (gluon fusion + VBF), Run 2, 126-140 fb^-1 each:
     mu_HH = 0.8 +0.7/-0.6 (stat) +0.4/-0.2 (theory) +-0.3 (exp); quoted central value,
     each error the mean of its two sides; the paper's theory part (HH normalization,
     single-Higgs backgrounds) is ThErr.
     The prediction is gluon fusion only (VBF is 5% of the SM rate).
   ============================================================ *)

RegisterObs["LHC_diHiggs_runII", <|
  "Label"        -> "LHC_diHiggs_runII",
  "Class"        -> "Higgs_LHC",
  "Subclass"     -> "HH",
  "Subclasses"   -> {"HH"},
  "NBins"        -> 1,
  "BinLabels"    -> {"\!\(\*SubscriptBox[\(\[Mu]\), \(HH\)]\)(LHC)"},
  "SMValue"      -> <|
    "LO"   -> {1.},
    "best" -> {1.}
  |>,
  "Scale"        -> {250.},
  "BSMShift"     -> Lookup[BSMShiftTable, "LHC_diHiggs_runII", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>],
  "StatCorrMat"  -> {{1.}},
  "SystCorrMat"  -> {{1.}},
  "ThCorrMat"    -> {{1.}},
  "Measurements" -> <|
    "ATLASCMS_13TeV" -> <|
      "Central" -> {0.8},
      "StatErr" -> {0.65},
      "SystErr" -> {0.3},
      "ThErr"   -> {0.3}
    |>
  |>
|>];
