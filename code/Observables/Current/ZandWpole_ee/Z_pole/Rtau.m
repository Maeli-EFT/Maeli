(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/Rtau.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   SM value from the closed-form SM source (see below) + SMValueAlt
   (arXiv:2103.12074) Legacy overlay; intrinsic SM theory error as ThErr
   (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): the LEP lineshape combination as revised by P. Janot
     and S. Jadach, Phys. Lett. B 803 (2020) 135319, arXiv:1912.02067,
     Table B.13 (non-universal fit; the corrected Bhabha luminosity), with
     its correlation matrix (block Z1-LEP). The original combination is
     arXiv:hep-ex/0509008, Phys. Rept. 427 (2006) 257. m_Z, the ninth
     parameter of that fit, is not an observable here: the eight values
     and their matrix are the marginal over it.
   Reference (SM value): Gamma_had/Gamma_tau of our closed-form SM source (the
     partial widths of arXiv:1906.08815, Dubovyk et al.) at the PDG 2025
     input point: R_e = R_mu = 20.7314, R_tau = 20.7784. PDG 2025 Table 10.3
     lists 20.747 (e, mu) and 20.794 (tau). These agree with the
     lepton-averaged ratio Gamma_had/<Gamma_l> (20.7472) and with that ratio
     times Gamma_e/Gamma_tau (20.7942); Maeli uses the ratios to the
     individual widths, as LEP measured them.
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction, arXiv:1906.08815 (Dubovyk et al.), Table 8. The uncertainty
     in PDG's Table 10.3 is not used, since it contains the errors of the
     inputs.
   ============================================================ *)

RegisterObs["Rtau", <|"Label" -> "Rtau", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {20.7784}, "NLO" -> {20.7784}, "best" -> {20.7784}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"LEP" -> <|"Central" -> {20.7644}, "ExpErr" -> {0.0448}, "ThErr" -> {0.006}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "Rtau", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {20.781}, "NLO" -> {20.781}, "best" -> {20.781}|>|>];
