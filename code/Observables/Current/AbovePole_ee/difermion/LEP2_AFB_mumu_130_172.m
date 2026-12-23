(* ============================================================
   Observables/Current/AbovePole_ee/difermion/LEP2_AFB_mumu_130_172.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   AFB_mumu of e+e- -> f fbar, LEP combination (arXiv:1302.3415 Table 3.4), sqrt(s'/s) > 0.85,
     ISR-FSR interference subtracted, 4 pi; at nominal sqrt(s) = 130, 136, 161, 172 GeV
     (actual 130.1, 136.1, 161.3, 172.1). Errors: stat (+) syst of the table; correlation
     between all quantities and energies from our rebuild of the combination.
   SM value: ZFITTER (the table). Theory error 0.004 (absolute): the shared systematic LEP2_AFB_theory_<f> of the block, with the shapes, fully correlated between the energies (our assumption).
   SMEFT: our tree-level calculation, scheme {alpha(MZ), MZ, GF},
     linear and quadratic terms, the 87 real coefficients of the general flavor structure (imaginary parts 0).
     Shift = the SM value above times the relative change of our Born prediction folded with
     initial-state radiation (structure functions of both beams, the cuts of the measurement in the lab); ratios,
     asymmetries and shapes formed from those rates and expanded to second order. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119).
   ============================================================ *)

RegisterObs["LEP2_AFB_mumu_130_172", <|
  "Label"        -> "LEP2_AFB_mumu_130_172",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 4,
  "BinLabels"    -> {"AFB_mumu 130 GeV", "AFB_mumu 136 GeV", "AFB_mumu 161 GeV", "AFB_mumu 172 GeV"},
  "SMValue"      -> <|"LO" -> {0.705, 0.684, 0.61, 0.591},
      "best" -> {0.705, 0.684, 0.61, 0.591}|>,
  "Scale"        -> {130.1, 136.1, 161.3, 172.1},
  "BSMShift"     -> Lookup[BSMShiftTable, "LEP2_AFB_mumu_130_172",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 4], "Quadratic" -> ConstantArray[0, 4]|>|>],
  "CorrMat"      -> {{1., 0.014083, 0.010393999999999997, 0.008022999999999999}, {0.014083, 1., 0.018249999999999995, 0.012947}, {0.010393999999999997, 0.018249999999999995, 1., 0.009187}, {0.008022999999999999, 0.012947, 0.009187, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0.}, {0., 1., 0., 0.}, {0., 0., 1., 0.}, {0., 0., 0., 1.}},
  "Measurements" -> <|
    "LEP" -> <|"Central" -> {0.694, 0.707, 0.542, 0.673},
      "ExpErr" -> {0.06020797289396147, 0.06198386886924694, 0.07003570517957251, 0.07792945527847606}|>
  |>
|>];
