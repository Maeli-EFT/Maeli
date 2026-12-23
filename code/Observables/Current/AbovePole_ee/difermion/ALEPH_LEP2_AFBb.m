(* ============================================================
   Observables/Current/AbovePole_ee/difermion/ALEPH_LEP2_AFBb.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   AFBb above the Z from ALEPH, final publications:
     ALEPH, Eur. Phys. J. C12 (2000) 183, hep-ex/9904011, Sec. 5.4 and Table 11 (the jet-charge constraint of the b-enriched sample)
     ALEPH, Eur. Phys. J. C49 (2007) 411, hep-ex/0609051, Table 27
   Errors: stat, syst as published (asymmetric ones symmetrized); systematic errors fully correlated between the
     energies of one paper unless the paper gives a correlation matrix (our assumption). SM value: the paper's
     (ZFITTER), except where noted. The paper's linear dependence of the measured value on assumed values of
     other quantities (R_c, R_b, A_FB^c) is included in the prediction.
   Note: from the jet-charge constraint of the b-enriched sample (Table 11), with its sigma_b and A_c terms
   SMEFT: our tree-level calculation, scheme {alpha(MZ), MZ, GF},
     linear and quadratic terms, the 87 real coefficients of the general flavor structure (imaginary parts 0).
     Shift = the SM value above times the relative change of our Born prediction folded with
     initial-state radiation (structure functions of both beams, the cuts of the measurement in the lab); ratios,
     asymmetries and shapes formed from those rates and expanded to second order. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119) and the papers above.
   ============================================================ *)

RegisterObs["ALEPH_LEP2_AFBb", <|
  "Label"        -> "ALEPH_LEP2_AFBb",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 8,
  "BinLabels"    -> {"AFBb 183 GeV", "AFBb 189 GeV", "AFBb 192 GeV", "AFBb 196 GeV", "AFBb 200 GeV", "AFBb 202 GeV", "AFBb 205 GeV", "AFBb 207 GeV"},
  "SMValue"      -> <|"LO" -> {0.57, 0.569, 0.571, 0.574, 0.576, 0.578, 0.579, 0.58},
      "best" -> {0.57, 0.569, 0.571, 0.574, 0.576, 0.578, 0.579, 0.58}|>,
  "Scale"        -> {182.7, 188.63, 191.58, 195.52, 199.52, 201.62, 204.86, 206.53},
  "BSMShift"     -> Lookup[BSMShiftTable, "ALEPH_LEP2_AFBb",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 8], "Quadratic" -> ConstantArray[0, 8]|>|>],
  "CorrMat"      -> {{1., 0., 0., 0., 0., 0., 0., 0.}, {0., 1., 0.06521731402763357, 0.061149788752286646, 0.1803415960558743, 0.10302697059531574, 0.08092475571660443, 0.07925702949815483}, {0., 0.06521731402763357, 1., 0.029521089381099437, 0.08706293978973904, 0.04973800351018359, 0.039067787402032234, 0.03826266451015286}, {0., 0.061149788752286646, 0.029521089381099437, 1., 0.0816329291641754, 0.04663590417599078, 0.03663117658665407, 0.03587626823919908}, {0., 0.1803415960558743, 0.08706293978973904, 0.0816329291641754, 1., 0.13753757068036462, 0.10803185073627483, 0.1058054918389868}, {0., 0.10302697059531574, 0.04973800351018359, 0.04663590417599078, 0.13753757068036462, 1., 0.06171728848243814, 0.060445396596916376}, {0., 0.08092475571660443, 0.039067787402032234, 0.03663117658665407, 0.10803185073627483, 0.06171728848243814, 1., 0.047478140195079475}, {0., 0.07925702949815483, 0.03826266451015286, 0.03587626823919908, 0.1058054918389868, 0.060445396596916376, 0.047478140195079475, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0., 0., 0., 0.}, {0., 1., 0., 0., 0., 0., 0., 0.}, {0., 0., 1., 0., 0., 0., 0., 0.}, {0., 0., 0., 1., 0., 0., 0., 0.}, {0., 0., 0., 0., 1., 0., 0., 0.}, {0., 0., 0., 0., 0., 1., 0., 0.}, {0., 0., 0., 0., 0., 0., 1., 0.}, {0., 0., 0., 0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "ALEPH" -> <|"Central" -> {0.33, 0.335, 0.566, 0.205, 0.605, 0.678, 0.642, -0.263},
      "ExpErr" -> {0.19, 0.17956892826989865, 0.6086583606589168, 0.2464345754962156, 0.2364148895480147, 0.4958800258126959, 0.3588049609467517, 0.24578242410717654}|>
  |>
|>];
