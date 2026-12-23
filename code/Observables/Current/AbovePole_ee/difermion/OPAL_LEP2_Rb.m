(* ============================================================
   Observables/Current/AbovePole_ee/difermion/OPAL_LEP2_Rb.m
   Generated file -- do not edit by hand.
   Convention: T = SM + Shift, additive. WCs dimensionless, Lambda = 1 TeV
   (DsixTools / Warsaw names, D = d + i g A).
   ------------------------------------------------------------
   Rb above the Z from OPAL, final publications:
     OPAL, Eur. Phys. J. C16 (2000) 41, hep-ex/0002024, Tables 2, 3, 9 (R_b at 183, 189 GeV superseded by PLB 609 212)
     OPAL, Phys. Lett. B609 (2005) 212, hep-ex/0410034, Tables 4 and 2 (SM values only in a figure; see the note)
   Errors: stat, syst as published (asymmetric ones symmetrized); systematic errors fully correlated between the
     energies of one paper unless the paper gives a correlation matrix (our assumption). SM value: the paper's
     (ZFITTER), except where noted. The paper's linear dependence of the measured value on assumed values of
     other quantities (R_c, R_b, A_FB^c) is included in the prediction.
   Note: systematic errors fully correlated between the energies, as the paper assumes for its average (Sec. 5); SM values at 183 to 207 GeV: our folded R_b, scaled to OPAL's at 183 and 189 GeV (Eur. Phys. J. C16 (2000) 41, Table 9)
   SMEFT: our tree-level calculation, scheme {alpha(MZ), MZ, GF},
     linear and quadratic terms, the 87 real coefficients of the general flavor structure (imaginary parts 0).
     Shift = the SM value above times the relative change of our Born prediction folded with
     initial-state radiation (structure functions of both beams, the cuts of the measurement in the lab); ratios,
     asymmetries and shapes formed from those rates and expanded to second order. LO only ("NLO" falls back to it).
   Reference: arXiv:1302.3415 (Phys. Rept. 532 (2013) 119) and the papers above.
   ============================================================ *)

RegisterObs["OPAL_LEP2_Rb", <|
  "Label"        -> "OPAL_LEP2_Rb",
  "Class"        -> "AbovePole_ee",
  "Subclass"     -> "difermion",
  "Subclasses"   -> {"difermion"},
  "NBins"        -> 11,
  "BinLabels"    -> {"Rb 133 GeV", "Rb 161 GeV", "Rb 172 GeV", "Rb 183 GeV", "Rb 189 GeV", "Rb 192 GeV", "Rb 196 GeV", "Rb 200 GeV", "Rb 202 GeV", "Rb 205 GeV", "Rb 207 GeV"},
  "SMValue"      -> <|"LO" -> {0.184, 0.171, 0.168, 0.16516465803851865, 0.16383666588020918, 0.1632160906467509, 0.1624588523170004, 0.16173541666161662, 0.16137552678645042, 0.16077233009542946, 0.16053840678528453},
      "best" -> {0.184, 0.171, 0.168, 0.16516465803851865, 0.16383666588020918, 0.1632160906467509, 0.1624588523170004, 0.16173541666161662, 0.16137552678645042, 0.16077233009542946, 0.16053840678528453}|>,
  "Scale"        -> {133.3, 161.3, 172.1, 182.7, 188.6, 191.6, 195.5, 199.5, 201.6, 205.3, 206.8},
  "BSMShift"     -> Lookup[BSMShiftTable, "OPAL_LEP2_Rb",
     <|"LO" -> <|"Linear" -> ConstantArray[0, 11], "Quadratic" -> ConstantArray[0, 11]|>|>],
  "CorrMat"      -> {{1., 0.057101490787891236, 0.042362265359147326, 0., 0., 0., 0., 0., 0., 0., 0.}, {0.057101490787891236, 1., 0.02853371910167801, 0., 0., 0., 0., 0., 0., 0., 0.}, {0.042362265359147326, 0.02853371910167801, 1., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 1., 0.1864770629347978, 0.08458515407937273, 0.12062940731025033, 0.12726337860757053, 0.07392245684954106, 0.11461557146618478, 0.14277457696679913}, {0., 0., 0., 0.1864770629347978, 1., 0.12006939348014414, 0.17123453789561785, 0.1806515203283326, 0.1049335980420117, 0.16269784336399212, 0.20266980709997023}, {0., 0., 0., 0.08458515407937273, 0.12006939348014414, 1., 0.07767121351903403, 0.08194271424677999, 0.04759740645202021, 0.07379900741002546, 0.09193010974642914}, {0., 0., 0., 0.12062940731025033, 0.17123453789561785, 0.07767121351903403, 1., 0.11686094516901517, 0.06788007886613834, 0.10524696231684351, 0.13110426733126132}, {0., 0., 0., 0.12726337860757053, 0.1806515203283326, 0.08194271424677999, 0.11686094516901517, 1., 0.0716131196303992, 0.1110349815296408, 0.13831429982520257}, {0., 0., 0., 0.07392245684954106, 0.1049335980420117, 0.04759740645202021, 0.06788007886613834, 0.0716131196303992, 1., 0.06449599814746859, 0.08034151672203678}, {0., 0., 0., 0.11461557146618478, 0.16269784336399212, 0.07379900741002546, 0.10524696231684351, 0.1110349815296408, 0.06449599814746859, 1., 0.12456821978060993}, {0., 0., 0., 0.14277457696679913, 0.20266980709997023, 0.09193010974642914, 0.13110426733126132, 0.13831429982520257, 0.08034151672203678, 0.12456821978060993, 1.}},
  "ThCorrMat"    -> {{1., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 1., 0., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 1., 0., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 1., 0., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 1., 0., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 1., 0., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 1., 0., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 1., 0., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 1., 0., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 0., 1., 0.}, {0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 1.}},
  "Measurements" -> <|
    "OPAL" -> <|"Central" -> {0.19, 0.195, 0.091, 0.207, 0.165, 0.174, 0.181, 0.164, 0.154, 0.158, 0.169},
      "ExpErr" -> {0.024041630560342614, 0.0356931365951495, 0.034365680554879166, 0.019313207915827964, 0.0116619037896906, 0.025709920264364885, 0.01802775637731995, 0.017088007490635063, 0.024515301344262524, 0.018973665961010275, 0.015231546211727818}|>
  |>
|>];
