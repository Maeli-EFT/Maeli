(* ============================================================
   Observables/Current/AbovePole_ee/difermion/L3_LEP2_AFBb.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   AFBb above the Z from L3, final publications:
     L3, Phys. Lett. B485 (2000) 71, hep-ex/0005023, sections 'Measurement of A_FB^b' and 'Results', Table 7
   Errors: stat, syst as published (asymmetric ones symmetrized); systematic errors fully correlated between the
     energies of one paper unless the paper gives a correlation matrix (our assumption). SM value: the paper's
     (ZFITTER), except where noted. The paper's linear dependence of the measured value on assumed values of
     other quantities (R_c, R_b, A_FB^c) is included in the prediction.
   SMEFT: our tree-level calculation, scheme {alpha(MZ), MZ, GF},
     linear and quadratic terms, the 87 real coefficients of the general flavor structure (imaginary parts 0).
     Shift = the SM value above times the relative change of our Born prediction folded with
     initial-state radiation (structure functions of both beams, the cuts of the measurement in the lab); ratios,
     asymmetries and shapes formed from those rates and expanded to second order. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119) and the papers above.
   ============================================================ *)

RegisterObs["L3_LEP2_AFBb", <|
  "Label"        -> "L3_LEP2_AFBb",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 1,
  "BinLabels"    -> {"AFBb 189 GeV"},
  "SMValue"      -> <|"LO" -> {0.58},
      "best" -> {0.58}|>,
  "Scale"        -> {188.6},
  "BSMShift"     -> Lookup[BSMShiftTable, "L3_LEP2_AFBb",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>],
  "CorrMat"      -> {{1.}},
  "ThCorrMat"    -> {{1.}},
  "Measurements" -> <|
    "L3" -> <|"Central" -> {0.61},
      "ExpErr" -> {0.20124611797498107}|>
  |>
|>];
