(* ============================================================
   Observables/Current/AbovePole_ee/difermion/L3_LEP2_Rb.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Rb above the Z from L3, final publications:
     L3, Phys. Lett. B485 (2000) 71, hep-ex/0005023, Tables 9 and 2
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

RegisterObs["L3_LEP2_Rb", <|
  "Label"        -> "L3_LEP2_Rb",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 5,
  "BinLabels"    -> {"Rb 133 GeV", "Rb 161 GeV", "Rb 172 GeV", "Rb 183 GeV", "Rb 189 GeV"},
  "SMValue"      -> <|"LO" -> {0.185, 0.172, 0.169, 0.167, 0.166},
      "best" -> {0.185, 0.172, 0.169, 0.167, 0.166}|>,
  "Scale"        -> {133.2, 161.3, 172.1, 182.7, 188.6},
  "BSMShift"     -> Lookup[BSMShiftTable, "L3_LEP2_Rb",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 5], "Quadratic" -> ConstantArray[0, 5]|>|>],
  "CorrMat"      -> {{1., 0.030042088406305484, 0.03265192467564727, 0.04166088083498333, 0.07625779813986858}, {0.030042088406305484, 1., 0.021737453291558788, 0.02773500981126145, 0.05076730825668095}, {0.03265192467564727, 0.021737453291558788, 1., 0.030144424015661034, 0.055177599598388465}, {0.04166088083498333, 0.02773500981126145, 0.030144424015661034, 1., 0.07040158962951905}, {0.07625779813986858, 0.05076730825668095, 0.055177599598388465, 0.07040158962951905, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0.}, {0., 1., 0., 0., 0.}, {0., 0., 1., 0., 0.}, {0., 0., 0., 1., 0.}, {0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "L3" -> <|"Central" -> {0.177, 0.152, 0.212, 0.145, 0.163},
      "ExpErr" -> {0.023537204591879638, 0.03535533905932738, 0.0455411901469428, 0.02039607805437114, 0.01392838827718412}|>
  |>
|>];
