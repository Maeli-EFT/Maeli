(* ============================================================
   Observables/Current/AbovePole_ee/difermion/OPAL_LEP2_AFBb.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   AFBb above the Z from OPAL, final publications:
     OPAL, Eur. Phys. J. C16 (2000) 41, hep-ex/0002024, Tables 8 and 9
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

RegisterObs["OPAL_LEP2_AFBb", <|
  "Label"        -> "OPAL_LEP2_AFBb",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 5,
  "BinLabels"    -> {"AFBb 133 GeV", "AFBb 161 GeV", "AFBb 172 GeV", "AFBb 183 GeV", "AFBb 189 GeV"},
  "SMValue"      -> <|"LO" -> {0.48, 0.55, 0.56, 0.57, 0.58},
      "best" -> {0.48, 0.55, 0.56, 0.57, 0.58}|>,
  "Scale"        -> {133.3, 161.3, 172.1, 182.7, 188.6},
  "BSMShift"     -> Lookup[BSMShiftTable, "OPAL_LEP2_AFBb",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 5], "Quadratic" -> ConstantArray[0, 5]|>|>],
  "CorrMat"      -> {{1., 0.09104892614767962, 0.07333933865331135, 0.1454199372240262, 0.20134086485296027}, {0.09104892614767962, 1., 0.04841164320854632, 0.09599238615415165, 0.1329060541251767}, {0.07333933865331135, 0.04841164320854632, 1., 0.07732126466686699, 0.10705499257346339}, {0.1454199372240262, 0.09599238615415165, 0.07732126466686699, 1., 0.21227257547472764}, {0.20134086485296027, 0.1329060541251767, 0.10705499257346339, 0.21227257547472764, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0.}, {0., 1., 0., 0., 0.}, {0., 0., 1., 0., 0.}, {0., 0., 0., 1., 0.}, {0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "OPAL" -> <|"Central" -> {0.19, -0.03, 0.82, 0.77, 0.63},
      "ExpErr" -> {0.32310988842807026, 0.44869254506844664, 0.7089605066574582, 0.25539185578244267, 0.18445866745696718}|>
  |>
|>];
