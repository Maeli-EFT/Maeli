(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/AsFB.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   FCC-ee projection: measurement errors from the FCC note for the 2026
     European Strategy (DOI 10.17181/n2emg-43f06), Table 5; theory errors from
     arXiv:2609.18607.
   SM value and Asimov centrals: 0.103275 = 3/4 A_e A_s of the closed-form
     SM source (the parameterized partial widths of Dubovyk et al.,
     arXiv:1906.08815) at the PDG 2025 input point (0.10327465), as for R_e,
     R_mu, R_tau. PDG 2025 Table 10.3 lists 0.1027; 3/4 A_e A_s with
     the A_e and A_s of that table is 0.1031. The other asymmetries have
     their Table 10.3 values.
   ============================================================ *)

RegisterObs["AsFB", <|"Label" -> "AsFB", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.103275}, "NLO" -> {0.103275}, "best" -> {0.103275}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {0.103275}, "StatErr" -> {7.4*^-6}, "SystErr" -> {7.4*^-6}|>, "FCCee2" -> <|"Central" -> {0.103275}, "StatErr" -> {7.4*^-6}, "SystErr" -> {7.4*^-6}, "ThErr" -> {4.6*^-6}|>, "FCCee1" -> <|"Central" -> {0.103275}, "StatErr" -> {7.4*^-6}, "SystErr" -> {7.4*^-6}, "ThErr" -> {3.14*^-5}|>, "FCCee0" -> <|"Central" -> {0.103275}, "StatErr" -> {7.4*^-6}, "SystErr" -> {7.4*^-6}, "ThErr" -> {5.27*^-5}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "AsFB", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
