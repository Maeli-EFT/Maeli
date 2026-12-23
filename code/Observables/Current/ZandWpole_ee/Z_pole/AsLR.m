(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/AsLR.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   PDG 2025 SM default + SMValueAlt (arXiv:2103.12074) Legacy
   overlay; intrinsic SM theory error as ThErr (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference: PDG 2025 (rpp2025-rev-standard-model).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction: the sin^2 theta_eff errors of arXiv:1906.08815, Table 8
     (4.3e-5 for leptons, 5.3e-5 for b quarks, used as a proxy for c and s),
     propagated to the asymmetry. The uncertainty in PDG's Table 10.3 is not
     used, since it contains the errors of the inputs.
   ============================================================ *)

RegisterObs["AsLR", <|"Label" -> "AsLR", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.9357}, "NLO" -> {0.9357}, "best" -> {0.9357}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"SLD" -> <|"Central" -> {0.895}, "ExpErr" -> {0.091}, "ThErr" -> {0.000034}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AsLR", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {0.936}, "NLO" -> {0.936}, "best" -> {0.936}|>|>];
