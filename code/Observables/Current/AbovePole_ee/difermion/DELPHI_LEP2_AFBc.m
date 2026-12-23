(* ============================================================
   Observables/Current/AbovePole_ee/difermion/DELPHI_LEP2_AFBc.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   AFBc above the Z from DELPHI, final publications:
     DELPHI, Eur. Phys. J. C11 (1999) 383, Tables 9 and 12 (130-136 and 161-172 GeV combined)
   Errors: stat, syst as published (asymmetric ones symmetrized); systematic errors fully correlated between the
     energies of one paper unless the paper gives a correlation matrix (our assumption). SM value: the paper's
     (ZFITTER), except where noted. The paper's linear dependence of the measured value on assumed values of
     other quantities (R_c, R_b, A_FB^c) is included in the prediction.
   Note: single error as printed, taken as the total; the tag responses of Table 12 (to A_b, the light-quark asymmetries and all flavor fractions) are in the prediction
   SMEFT: our tree-level calculation, scheme {alpha(MZ), MZ, GF},
     linear and quadratic terms, the 87 real coefficients of the general flavor structure (imaginary parts 0).
     Shift = the SM value above times the relative change of our Born prediction folded with
     initial-state radiation (structure functions of both beams, the cuts of the measurement in the lab); ratios,
     asymmetries and shapes formed from those rates and expanded to second order. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119) and the papers above.
   ============================================================ *)

RegisterObs["DELPHI_LEP2_AFBc", <|
  "Label"        -> "DELPHI_LEP2_AFBc",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 2,
  "BinLabels"    -> {"AFBc 133 GeV", "AFBc 167 GeV"},
  "SMValue"      -> <|"LO" -> {0.679, 0.663},
      "best" -> {0.679, 0.663}|>,
  "Scale"        -> {133.25, 166.71},
  "BSMShift"     -> Lookup[BSMShiftTable, "DELPHI_LEP2_AFBc",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 2], "Quadratic" -> ConstantArray[0, 2]|>|>],
  "CorrMat"      -> {{1., 0.}, {0., 1.}},
  "ThCorrMat"    -> {{1., 0.}, {0., 1.}},
  "Measurements" -> <|
    "DELPHI" -> <|"Central" -> {0.9, 1.14},
      "ExpErr" -> {1.17, 0.81}|>
  |>
|>];
