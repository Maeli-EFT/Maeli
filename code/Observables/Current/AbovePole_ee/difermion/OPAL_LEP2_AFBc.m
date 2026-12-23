(* ============================================================
   Observables/Current/AbovePole_ee/difermion/OPAL_LEP2_AFBc.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   AFBc above the Z from OPAL, final publications:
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

RegisterObs["OPAL_LEP2_AFBc", <|
  "Label"        -> "OPAL_LEP2_AFBc",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 5,
  "BinLabels"    -> {"AFBc 133 GeV", "AFBc 161 GeV", "AFBc 172 GeV", "AFBc 183 GeV", "AFBc 189 GeV"},
  "SMValue"      -> <|"LO" -> {0.69, 0.69, 0.67, 0.67, 0.66},
      "best" -> {0.69, 0.69, 0.67, 0.67, 0.66}|>,
  "Scale"        -> {133.3, 161.3, 172.1, 182.7, 188.6},
  "BSMShift"     -> Lookup[BSMShiftTable, "OPAL_LEP2_AFBc",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 5], "Quadratic" -> ConstantArray[0, 5]|>|>],
  "CorrMat"      -> {{1., 0.07603398090446593, 0.08737567835084076, 0.1416809582519223, 0.19496895321295857}, {0.07603398090446593, 1., 0.0456496352990855, 0.07402156063447578, 0.10186200298301182}, {0.08737567835084076, 0.0456496352990855, 1., 0.08506307306402426, 0.11705636746810474}, {0.1416809582519223, 0.07402156063447578, 0.08506307306402426, 1., 0.189808635828584}, {0.19496895321295857, 0.10186200298301182, 0.11705636746810474, 0.189808635828584, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0.}, {0., 1., 0., 0., 0.}, {0., 0., 1., 0., 0.}, {0., 0., 0., 1., 0.}, {0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "OPAL" -> <|"Central" -> {0.5, 0.87, 0.69, 0.55, 0.5},
      "ExpErr" -> {0.34077118422777475, 0.6020797289396148, 0.5239274758971895, 0.29618406439239775, 0.21523243250030882}|>
  |>
|>];
