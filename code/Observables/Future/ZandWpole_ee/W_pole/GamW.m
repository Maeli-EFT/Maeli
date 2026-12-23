(* ============================================================
   Observables/Future/ZandWpole_ee/W_pole/GamW.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs are dimensionless (Lambda = 1 TeV implicit).
   ------------------------------------------------------------
   FCC-ee projection: measurement errors (absolute) from the FCC Feasibility
     Study Report, arXiv:2505.00272v1, Table 2 (the same in Tables 4 and 6 of
     the FCC note for the 2026 European Strategy, DOI 10.17181/n2emg-43f06);
     theory errors from arXiv:2609.18607.
   SM value: PDG 2025 (rpp2025-rev-standard-model), Sec. 10, Eq. (10.69).
   ============================================================ *)


RegisterObs["GamW", <|"Label" -> "GamW", "Class" -> "ZandWpole_ee", "Subclass" -> "W_pole",
 "Subclasses" -> {"W_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {2.090}, "NLO" -> {2.090}, "best" -> {2.090}|>,
 "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}},
 "Measurements" -> <|"FCCee3" -> <|"Central" -> {2.090},
     "StatErr" -> {2.7*^-4}, "SystErr" -> {2.*^-4}|>, "FCCee2" -> <|"Central" -> {2.090},
     "StatErr" -> {2.7*^-4}, "SystErr" -> {2.*^-4}, "ThErr" -> {0.}|>,
   "FCCee1" -> <|"Central" -> {2.090}, "StatErr" -> {2.7*^-4}, "SystErr" -> {2.*^-4},
     "ThErr" -> {3.00*^-4}|>, "FCCee0" -> <|"Central" -> {2.090}, "StatErr" -> {2.7*^-4}, "SystErr" -> {2.*^-4},
     "ThErr" -> {3.00*^-4}|>|>,"BSMShift" -> Lookup[BSMShiftTable, "GamW", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];