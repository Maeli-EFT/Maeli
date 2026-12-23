(* ============================================================
   Observables/Current/AbovePole_ee/W_branching/LEP2_W_branching.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Leptonic W branching fractions B(W -> e nu), B(W -> mu nu), B(W -> tau nu), LEP combination
     without lepton universality: arXiv:1302.3415 Table E.6 (= Table 5.5), total errors and their
     correlation. SM value 0.1083 each (ZFITTER, as quoted in Sec. 5.2.2).
   SMEFT: our tree-level calculation, scheme {alpha, MZ, GF},
     ratio of tree-level partial widths, expanded to second order. Shift = 0.1083 x relative change.
     The alpha_s dependence of the SM value is not included.
     CP-odd coefficients and imaginary parts set to zero. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119).
   ============================================================ *)

RegisterObs["LEP2_W_branching", <|
  "Label"        -> "LEP2_W_branching",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "W_branching",
  "Subclasses"   -> {"W_branching"},
  "NBins"        -> 3,
  "BinLabels"    -> {"B(W -> e nu)", "B(W -> mu nu)", "B(W -> tau nu)"},
  "SMValue"      -> <|"LO" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001},
      "best" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001}|>,
  "Scale"        -> {91.1876, 91.1876, 91.1876},
  "BSMShift"     -> Lookup[BSMShiftTable, "LEP2_W_branching",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 3], "Quadratic" -> ConstantArray[0, 3]|>|>],
  "CorrMat"      -> {{1., 0.136, -0.201}, {0.136, 1., -0.122}, {-0.201, -0.122, 1.}},
  "ThCorrMat"    -> {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}},
  "Measurements" -> <|
    "LEP" -> <|"Central" -> {0.10710000000000001, 0.1063, 0.11380000000000001},
      "ExpErr" -> {0.0016, 0.0015, 0.0021}|>
  |>
|>];
