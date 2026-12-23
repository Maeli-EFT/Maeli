(* ============================================================
   Observables/Current/AbovePole_ee/difermion/ALEPH_LEP2_Rb.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Rb above the Z from ALEPH, final publications:
     ALEPH, Eur. Phys. J. C12 (2000) 183, hep-ex/9904011, Table 6
     ALEPH, Eur. Phys. J. C49 (2007) 411, hep-ex/0609051, Table 23
   Errors: stat, syst as published (asymmetric ones symmetrized); systematic errors fully correlated between the
     energies of one paper unless the paper gives a correlation matrix (our assumption). SM value: the paper's
     (ZFITTER), except where noted. The paper's linear dependence of the measured value on assumed values of
     other quantities (R_c, R_b, A_FB^c) is included in the prediction.
   Note: The SM values of the paper at 205 and 207 GeV are 0.1528 and 0.1526 (0.1633 at 202 GeV). Here our folded R_b, scaled to the paper's values at the other energies, is used at these two points. The seven points share the double-tag calibration: a common statistical component, fixed so that their average has the paper's statistical error 0.012 (Sec. 7.1: R_b = 0.151 +- 0.012 +- 0.007), keeps every printed error
   SMEFT: our tree-level calculation, scheme {alpha(MZ), MZ, GF},
     linear and quadratic terms, the 87 real coefficients of the general flavor structure (imaginary parts 0).
     Shift = the SM value above times the relative change of our Born prediction folded with
     initial-state radiation (structure functions of both beams, the cuts of the measurement in the lab); ratios,
     asymmetries and shapes formed from those rates and expanded to second order. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119) and the papers above.
   ============================================================ *)

RegisterObs["ALEPH_LEP2_Rb", <|
  "Label"        -> "ALEPH_LEP2_Rb",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 12,
  "BinLabels"    -> {"Rb 130 GeV", "Rb 136 GeV", "Rb 161 GeV", "Rb 172 GeV", "Rb 183 GeV", "Rb 189 GeV", "Rb 192 GeV", "Rb 196 GeV", "Rb 200 GeV", "Rb 202 GeV", "Rb 205 GeV", "Rb 207 GeV"},
  "SMValue"      -> <|"LO" -> {0.19, 0.186, 0.175, 0.173, 0.171, 0.1654, 0.1649, 0.1642, 0.1636, 0.1633, 0.162610652951773, 0.16235004812888512},
      "best" -> {0.19, 0.186, 0.175, 0.173, 0.171, 0.1654, 0.1649, 0.1642, 0.1636, 0.1633, 0.162610652951773, 0.16235004812888512}|>,
  "Scale"        -> {130.2, 136.2, 161.3, 172.1, 182.7, 188.63, 191.58, 195.52, 199.52, 201.62, 204.86, 206.53},
  "BSMShift"     -> Lookup[BSMShiftTable, "ALEPH_LEP2_Rb",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 12], "Quadratic" -> ConstantArray[0, 12]|>|>],
  "CorrMat"      -> {{1., 0.009008643435571279, 0.015733784856703827, 0.017280526983701052, 0.0230407407131045, 0., 0., 0., 0., 0., 0., 0.}, {0.009008643435571279, 1., 0.017292287035256353, 0.01899224092894156, 0.02532302974424866, 0., 0., 0., 0., 0., 0., 0.}, {0.015733784856703827, 0.017292287035256353, 1., 0.033170347440186126, 0.044227202992928094, 0., 0., 0., 0., 0., 0., 0.}, {0.017280526983701052, 0.01899224092894156, 0.033170347440186126, 1., 0.04857504927730592, 0., 0., 0., 0., 0., 0., 0.}, {0.0230407407131045, 0.02532302974424866, 0.044227202992928094, 0.04857504927730592, 1., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 1., 0.32185502127709836, 0.4236692236592993, 0.4173248112039488, 0.34668733726148776, 0.4304457627632322, 0.5140438501839993}, {0., 0., 0., 0., 0., 0.32185502127709836, 1., 0.2652693285728564, 0.26129694177146473, 0.21706914744891145, 0.2695122800967405, 0.32185502127709836}, {0., 0., 0., 0., 0., 0.4236692236592993, 0.2652693285728564, 1., 0.3439544675288952, 0.28573584719962897, 0.35476860986092207, 0.4236692236592993}, {0., 0., 0., 0., 0., 0.4173248112039488, 0.26129694177146473, 0.3439544675288952, 1., 0.2802203727256385, 0.3479206164045955, 0.4173248112039488}, {0., 0., 0., 0., 0., 0.34668733726148776, 0.21706914744891145, 0.28573584719962897, 0.2802203727256385, 1., 0.2917008582775066, 0.34668733726148776}, {0., 0., 0., 0., 0., 0.4304457627632322, 0.2695122800967405, 0.35476860986092207, 0.3479206164045955, 0.2917008582775066, 1., 0.4304457627632322}, {0., 0., 0., 0., 0., 0.5140438501839993, 0.32185502127709836, 0.4236692236592993, 0.4173248112039488, 0.34668733726148776, 0.4304457627632322, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 1., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 1., 0., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 1., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 1., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 1., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 1., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 1., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 1., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 0., 1., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 1., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "ALEPH" -> <|"Central" -> {0.176, 0.214, 0.159, 0.134, 0.176, 0.159, 0.144, 0.148, 0.173, 0.128, 0.135, 0.146},
      "ExpErr" -> {0.04418144406874904, 0.05024937810560445, 0.03452535300326414, 0.0366742416417845, 0.0196468827043885, 0.01746424919657298, 0.027892651361962704, 0.02118962010041709, 0.022472205054244233, 0.024738633753705965, 0.019924858845171277, 0.01746424919657298}|>
  |>
|>];
