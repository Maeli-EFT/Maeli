(* ============================================================
   Observables/Future/AbovePole_ee/W_branching/FCCee_W_branching.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Leptonic W branching fractions at FCC-ee, Asimov data (central value = SM = 0.1083).
   Errors: statistical 0.13e-4, systematic 0.10e-4 (e, mu) and 0.15e-4 (tau), absolute, uncorrelated:
     "Prospects in Electroweak, Higgs and Top physics at FCC" (FCC note for the ESPPU 2025-2026,
     doi:10.17181/n2emg-43f06), Table 6; from almost 5e8 W bosons at the WW, ZH and t tbar runs.
   The same in the four theory scenarios (experiments FCCee0-3); no theory error.
   SMEFT: our tree-level calculation, scheme {alpha, MZ, GF},
     ratio of tree-level partial widths, expanded to second order. Shift = 0.1083 x relative change.
     The alpha_s dependence of the SM value is not included.
     CP-odd coefficients and imaginary parts set to zero. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119) for the SM value; FCC note doi:10.17181/n2emg-43f06.
   ============================================================ *)

RegisterObs["FCCee_W_branching", <|
  "Label"        -> "FCCee_W_branching",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "W_branching",
  "Subclasses"   -> {"W_branching"},
  "NBins"        -> 3,
  "BinLabels"    -> {"B(W -> e nu)", "B(W -> mu nu)", "B(W -> tau nu)"},
  "SMValue"      -> <|"LO" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001},
      "best" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001}|>,
  "Scale"        -> {91.1876, 91.1876, 91.1876},
  "BSMShift"     -> Lookup[BSMShiftTable, "FCCee_W_branching",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 3], "Quadratic" -> ConstantArray[0, 3]|>|>],
  "StatCorrMat"  -> {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}},
  "SystCorrMat"  -> {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}},
  "ThCorrMat"    -> {{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}},
  "Measurements" -> <|
    "FCCee0" -> <|"Central" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001},
      "StatErr" -> {0.000013, 0.000013, 0.000013},
      "SystErr" -> {0.00001, 0.00001, 0.000015}|>,
    "FCCee1" -> <|"Central" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001},
      "StatErr" -> {0.000013, 0.000013, 0.000013},
      "SystErr" -> {0.00001, 0.00001, 0.000015}|>,
    "FCCee2" -> <|"Central" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001},
      "StatErr" -> {0.000013, 0.000013, 0.000013},
      "SystErr" -> {0.00001, 0.00001, 0.000015}|>,
    "FCCee3" -> <|"Central" -> {0.10830000000000001, 0.10830000000000001, 0.10830000000000001},
      "StatErr" -> {0.000013, 0.000013, 0.000013},
      "SystErr" -> {0.00001, 0.00001, 0.000015}|>
  |>
|>];
