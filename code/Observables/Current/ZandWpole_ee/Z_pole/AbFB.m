(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/AbFB.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   PDG 2025 SM default + SMValueAlt (arXiv:2103.12074) Legacy
   overlay; intrinsic SM theory error as ThErr (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): 0.0996 +- 0.0016 from PDG 2025 (rpp2025-rev-standard-model),
     Table 10.3, which includes the massive-b QCD correction of W. Bernreuther
     et al., arXiv:1611.07942 (after Eq. (4.11)). The LEP+SLD combination,
     arXiv:hep-ex/0509008v3, Phys. Rept. 427 (2006) 257, Table 5.10, has
     0.0992 +- 0.0016; the correlation coefficients of the block are those of
     that fit (Table 5.11).
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction: the sin^2 theta_eff errors of arXiv:1906.08815, Table 8
     (4.3e-5 for leptons, 5.3e-5 for b quarks, used as a proxy for c and s),
     propagated to the asymmetry. The uncertainty in PDG's Table 10.3 is not
     used, since it contains the errors of the inputs.
   ============================================================ *)

RegisterObs["AbFB", <|"Label" -> "AbFB", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.103}, "NLO" -> {0.103}, "best" -> {0.103}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"LEP" -> <|"Central" -> {0.0996}, "ExpErr" -> {0.0016}, "ThErr" -> {0.00024}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AbFB", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {0.1032}, "NLO" -> {0.1032}, "best" -> {0.1032}|>|>];
