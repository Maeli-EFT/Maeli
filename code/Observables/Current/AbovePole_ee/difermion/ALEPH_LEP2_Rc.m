(* ============================================================
   Observables/Current/AbovePole_ee/difermion/ALEPH_LEP2_Rc.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Rc above the Z from ALEPH, final publications:
     ALEPH, Eur. Phys. J. C12 (2000) 183, hep-ex/9904011, Sec. 5 (equation for R_c; SM 0.244)
     ALEPH, Eur. Phys. J. C49 (2007) 411, hep-ex/0609051, Table 25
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

RegisterObs["ALEPH_LEP2_Rc", <|
  "Label"        -> "ALEPH_LEP2_Rc",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 8,
  "BinLabels"    -> {"Rc 183 GeV", "Rc 189 GeV", "Rc 192 GeV", "Rc 196 GeV", "Rc 200 GeV", "Rc 202 GeV", "Rc 205 GeV", "Rc 207 GeV"},
  "SMValue"      -> <|"LO" -> {0.244, 0.2525, 0.2533, 0.2544, 0.2554, 0.256, 0.2567, 0.2571},
      "best" -> {0.244, 0.2525, 0.2533, 0.2544, 0.2554, 0.256, 0.2567, 0.2571}|>,
  "Scale"        -> {182.7, 188.63, 191.58, 195.52, 199.52, 201.62, 204.86, 206.53},
  "BSMShift"     -> Lookup[BSMShiftTable, "ALEPH_LEP2_Rc",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 8], "Quadratic" -> ConstantArray[0, 8]|>|>],
  "CorrMat"      -> {{1., 0., 0., 0., 0., 0., 0., 0.}, {0., 1., 0.12124230728613256, 0.16815715410772952, 0.171327708565478, 0.12381826278423916, 0.16311008932971005, 0.2012789259917653}, {0., 0.12124230728613256, 1., 0.0842050735075872, 0.08579273579047457, 0.062002273853000237, 0.08167774445705858, 0.100790875348703}, {0., 0.16815715410772952, 0.0842050735075872, 1., 0.11899033115227298, 0.08599412327845997, 0.11328303930593621, 0.13979201763841193}, {0., 0.171327708565478, 0.08579273579047457, 0.11899033115227298, 1., 0.08761551757683171, 0.11541895821562845, 0.14242775565998414}, {0., 0.12381826278423916, 0.062002273853000237, 0.08599412327845997, 0.08761551757683171, 1., 0.08341309773114766, 0.102932312734093}, {0., 0.16311008932971005, 0.08167774445705858, 0.11328303930593621, 0.11541895821562845, 0.08341309773114766, 1., 0.13559630338400025}, {0., 0.2012789259917653, 0.100790875348703, 0.13979201763841193, 0.14242775565998414, 0.102932312734093, 0.13559630338400025, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0., 0., 0., 0.}, {0., 1., 0., 0., 0., 0., 0., 0.}, {0., 0., 1., 0., 0., 0., 0., 0.}, {0., 0., 0., 1., 0., 0., 0., 0.}, {0., 0., 0., 0., 1., 0., 0., 0.}, {0., 0., 0., 0., 0., 1., 0., 0.}, {0., 0., 0., 0., 0., 0., 1., 0.}, {0., 0., 0., 0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "ALEPH" -> <|"Central" -> {0.276, 0.245, 0.283, 0.287, 0.258, 0.307, 0.299, 0.28},
      "ExpErr" -> {0.04348850422812907, 0.02641968962724581, 0.06087692502089769, 0.03511409973215888, 0.03733630940518894, 0.05166236541235796, 0.03921734310225515, 0.03178049716414141}|>
  |>
|>];
