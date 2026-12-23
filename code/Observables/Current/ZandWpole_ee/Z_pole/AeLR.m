(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/AeLR.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   PDG 2025 SM default + SMValueAlt (arXiv:2103.12074) Legacy
   overlay; intrinsic SM theory error as ThErr (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): LEP+SLD Z-pole combination, arXiv:hep-ex/0509008,
     Phys. Rept. 427 (2006) 257 (LEP: tau polarization, Eq. (4.10); SLD:
     Table 3.6). The LEP pair A_e, A_tau (block ZUC-LEP) is stored without
     its correlation rho = +0.012, following Table 1 of arXiv:2103.12074.
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction: the sin^2 theta_eff errors of arXiv:1906.08815, Table 8
     (4.3e-5 for leptons, 5.3e-5 for b quarks, used as a proxy for c and s),
     propagated to the asymmetry. The uncertainty in PDG's Table 10.3 is not
     used, since it contains the errors of the inputs.
   ============================================================ *)

RegisterObs["AeLR", <|"Label" -> "AeLR", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.1469}, "NLO" -> {0.1469}, "best" -> {0.1469}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"LEP" -> <|"Central" -> {0.1498}, "ExpErr" -> {0.0049}, "ThErr" -> {0.00034}, "ThErrAlt" -> {0.}|>, "SLD" -> <|"Central" -> {0.1516}, "ExpErr" -> {0.0021}, "ThErr" -> {0.00034}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AeLR", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {0.147}, "NLO" -> {0.147}, "best" -> {0.147}|>|>];
