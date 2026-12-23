(* ============================================================
   Observables/Current/AbovePole_ee/eeWW/LEP2_WW_total.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Total e+e- -> W+W- cross-section [pb] (CC03 diagrams, all decay channels), LEP combination,
     at sqrt(s) = 182.7, 188.6, 191.6, 195.5, 199.5, 201.6, 204.9, 206.6 GeV.
   Data: arXiv:1302.3415 Table E.2 (= Table 5.3), total errors, correlation Table E.3.
   SM value: YFSWW, Table E.4 (M_W = 80.35 GeV). Theory error (0.4 (+) 0.072 t1 t2)% of
     Sec. 5.2.1, fully correlated between the energies (our assumption).
   161.3 and 172.1 GeV are not used (threshold: the rate measures M_W).
   SMEFT: our tree-level calculation, scheme {alpha, MZ, GF},
     off-shell W bosons (running width, measured mass and width times their tree-level shifts),
     linear and quadratic terms.
     Photon radiation: the shift is the SM value above times the relative change of our Born-level
     prediction folded with the flux function of initial-state radiation and a Coulomb factor
     (LO and best SM values are therefore the same).
     CP-odd coefficients and imaginary parts set to zero. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119).
   ============================================================ *)

RegisterObs["LEP2_WW_total", <|
  "Label"        -> "LEP2_WW_total",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "eeWW",
  "Subclasses"   -> {"eeWW"},
  "NBins"        -> 8,
  "BinLabels"    -> {"sigma_WW 182.7 GeV", "sigma_WW 188.6 GeV", "sigma_WW 191.6 GeV", "sigma_WW 195.5 GeV", "sigma_WW 199.5 GeV", "sigma_WW 201.6 GeV", "sigma_WW 204.9 GeV", "sigma_WW 206.6 GeV"},
  "SMValue"      -> <|"LO" -> {15.361, 16.266, 16.568, 16.841, 17.017, 17.076, 17.128, 17.145},
      "best" -> {15.361, 16.266, 16.568, 16.841, 17.017, 17.076, 17.128, 17.145}|>,
  "Scale"        -> {182.7, 188.6, 191.6, 195.5, 199.5, 201.6, 204.9, 206.6},
  "BSMShift"     -> Lookup[BSMShiftTable, "LEP2_WW_total",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 8], "Quadratic" -> ConstantArray[0, 8]|>|>],
  "CorrMat"      -> {{1., 0.145, 0.065, 0.104, 0.105, 0.076, 0.104, 0.13}, {0.145, 1., 0.093, 0.148, 0.149, 0.108, 0.148, 0.186}, {0.065, 0.093, 1., 0.066, 0.067, 0.048, 0.066, 0.083}, {0.104, 0.148, 0.066, 1., 0.107, 0.077, 0.106, 0.133}, {0.105, 0.149, 0.067, 0.107, 1., 0.078, 0.106, 0.134}, {0.076, 0.108, 0.048, 0.077, 0.078, 1., 0.077, 0.097}, {0.104, 0.148, 0.066, 0.106, 0.106, 0.077, 1., 0.132}, {0.13, 0.186, 0.083, 0.133, 0.134, 0.097, 0.132, 1.}},
  "ThCorrMat"    -> {{1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}, {1., 1., 1., 1., 1., 1., 1., 1.}},
  "Measurements" -> <|
    "LEP" -> <|"Central" -> {15.92, 16.05, 16.42, 16.99, 16.77, 16.98, 16.81, 17.2},
      "ExpErr" -> {0.34, 0.21, 0.47, 0.29, 0.29, 0.4, 0.29, 0.24},
      "ThErr" -> {0.06879214674490433, 0.06847371332143187, 0.0687075800628729, 0.06900575156753762, 0.06921068796943092, 0.06926251576849264, 0.0692518639585201, 0.06923256283488492}|>
  |>
|>];
