(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/AsFB.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   SM value from the closed-form SM source (see below) + SMValueAlt
   (Legacy overlay, see below); intrinsic SM theory error as ThErr
   (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): PDG 2025 (rpp2025-rev-standard-model).
   Legacy SM value (SMValueAlt) 0.10308: not from Table 1 of
     arXiv:2103.12074, which has no A_s^FB row (it has the SLD A_s, 0.936).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction: the sin^2 theta_eff errors of arXiv:1906.08815, Table 8
     (4.3e-5 for leptons, 5.3e-5 for b quarks, used as a proxy for c and s),
     propagated to the asymmetry. The uncertainty in PDG's Table 10.3 is not
     used, since it contains the errors of the inputs.
   SM value: 0.103275 = 3/4 A_e A_s of the closed-form SM source (the
     parameterized partial widths of Dubovyk et al., arXiv:1906.08815) at the
     PDG 2025 input point (0.10327465), as for R_e, R_mu, R_tau. PDG 2025
     Table 10.3 lists 0.1027; 3/4 A_e A_s with the A_e and A_s of that table
     is 0.1031. The other asymmetries have their Table 10.3 values.
   ============================================================ *)

RegisterObs["AsFB", <|"Label" -> "AsFB", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.103275}, "NLO" -> {0.103275}, "best" -> {0.103275}|>, "SMValueAlt" -> <|"LO" -> {0.10308}, "NLO" -> {0.10308}, "best" -> {0.10308}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "BSMShift" -> Lookup[BSMShiftTable, "AsFB", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "Measurements" -> <|"LEP" -> <|"Central" -> {0.0976}, "ExpErr" -> {0.0114}, "ThErr" -> {0.00024}, "ThErrAlt" -> {0.}|>|>|>];
