(* ============================================================
   Observables/Future/AbovePole_ee/eeWW/FCCee_WW_total.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Total e+e- -> W+W- cross-section [pb] at FCC-ee, sqrt(s) = 240, 345, 365 GeV (10.8, 0.42, 2.7 ab^-1),
     Asimov data (central value = SM). Statistical error from all W pairs at 45% efficiency (uncorrelated
     between the energies); luminosity 1e-4, fully correlated between the energies (our assumption);
     theory error 0.07% in S0 only (experiment FCCee0; arXiv:2609.18607 Table 6, conservative), fully
     correlated between the energies. The same in FCCee1-3 without theory error.
   SMEFT: our tree-level calculation, scheme {alpha, MZ, GF}, linear and
     quadratic terms, off-shell W bosons (running width).
     Photon radiation: the Born predictions folded in sqrt(s') with the initial-state radiator and a
     Coulomb factor at the shifted W mass (as the LEP2 blocks); the SM value is ours (LO = best).
     CP-odd coefficients and imaginary parts set to zero. LO only ("NLO" falls back to it).
   Reference: FCC feasibility study (run plan, 45% efficiency, luminosity); arXiv:2609.18607 (theory).
   ============================================================ *)

RegisterObs["FCCee_WW_total", <|
  "Label"        -> "FCCee_WW_total",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "eeWW",
  "Subclasses"   -> {"eeWW"},
  "NBins"        -> 3,
  "BinLabels"    -> {"sigma_WW 240.0 GeV", "sigma_WW 345.0 GeV", "sigma_WW 365.0 GeV"},
  "SMValue"      -> <|"LO" -> {16.414004226065842, 11.924636792765293, 11.236723140191264},
      "best" -> {16.414004226065842, 11.924636792765293, 11.236723140191264}|>,
  "Scale"        -> {240., 345., 365.},
  "BSMShift"     -> Lookup[BSMShiftTable, "FCCee_WW_total",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 3], "Quadratic" -> ConstantArray[0, 3]|>|>],
  "StatCorrMat"  -> {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}},
  "SystCorrMat"  -> {{1., 1., 1.}, {1., 1., 1.}, {1., 1., 1.}},
  "ThCorrMat"    -> {{1., 1., 1.}, {1., 1., 1.}, {1., 1., 1.}},
  "Measurements" -> <|
    "FCCee0" -> <|"Central" -> {16.414004226065842, 11.924636792765293, 11.236723140191264},
      "StatErr" -> {0.0018377614439053036, 0.007943130136403251, 0.0030411070028242273},
      "SystErr" -> {0.0016414004226065842, 0.0011924636792765293, 0.0011236723140191265},
      "ThErr" -> {0.011489802958246089, 0.008347245754935706, 0.007865706198133884}|>,
    "FCCee1" -> <|"Central" -> {16.414004226065842, 11.924636792765293, 11.236723140191264},
      "StatErr" -> {0.0018377614439053036, 0.007943130136403251, 0.0030411070028242273},
      "SystErr" -> {0.0016414004226065842, 0.0011924636792765293, 0.0011236723140191265}|>,
    "FCCee2" -> <|"Central" -> {16.414004226065842, 11.924636792765293, 11.236723140191264},
      "StatErr" -> {0.0018377614439053036, 0.007943130136403251, 0.0030411070028242273},
      "SystErr" -> {0.0016414004226065842, 0.0011924636792765293, 0.0011236723140191265}|>,
    "FCCee3" -> <|"Central" -> {16.414004226065842, 11.924636792765293, 11.236723140191264},
      "StatErr" -> {0.0018377614439053036, 0.007943130136403251, 0.0030411070028242273},
      "SystErr" -> {0.0016414004226065842, 0.0011924636792765293, 0.0011236723140191265}|>
  |>
|>];
