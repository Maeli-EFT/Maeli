(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/Rc.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   FCC-ee projection: measurement errors from the FCC note for the 2026
     European Strategy (DOI 10.17181/n2emg-43f06), Table 5; theory errors from
     arXiv:2609.18607.
   ============================================================ *)

RegisterObs["Rc", <|"Label" -> "Rc", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.1722}, "NLO" -> {0.1722}, "best" -> {0.1722}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {0.1722}, "StatErr" -> {2.41*^-7}, "SystErr" -> {3.79*^-7}|>, "FCCee2" -> <|"Central" -> {0.1722}, "StatErr" -> {2.41*^-7}, "SystErr" -> {3.79*^-7}, "ThErr" -> {3.41*^-5}|>, "FCCee1" -> <|"Central" -> {0.1722}, "StatErr" -> {2.41*^-7}, "SystErr" -> {3.79*^-7}, "ThErr" -> {1.70*^-4}|>, "FCCee0" -> <|"Central" -> {0.1722}, "StatErr" -> {2.41*^-7}, "SystErr" -> {3.79*^-7}, "ThErr" -> {1.70*^-4}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "Rc", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
