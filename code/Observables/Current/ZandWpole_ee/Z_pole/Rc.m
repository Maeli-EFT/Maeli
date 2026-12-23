(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/Rc.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   PDG 2025 SM default + SMValueAlt (arXiv:2103.12074) Legacy
   overlay; intrinsic SM theory error as ThErr (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): LEP+SLD Z-pole combination, arXiv:hep-ex/0509008,
     Phys. Rept. 427 (2006) 257.
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction, arXiv:1906.08815 (Dubovyk et al.), Table 8. The uncertainty
     in PDG's Table 10.3 is not used, since it contains the errors of the
     inputs.
   ============================================================ *)

RegisterObs["Rc", <|"Label" -> "Rc", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.1722}, "NLO" -> {0.1722}, "best" -> {0.1722}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"LEP" -> <|"Central" -> {0.1721}, "ExpErr" -> {0.003}, "ThErr" -> {0.00005}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "Rc", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {0.17222}, "NLO" -> {0.17222}, "best" -> {0.17222}|>|>];
