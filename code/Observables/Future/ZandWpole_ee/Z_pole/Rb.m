(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/Rb.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   FCC-ee projection: the Asimov central is the default SM prediction;
   FCCee0 to FCCee2 carry the theory errors of the scenarios S0 to S2,
   FCCee3 none. The Legacy prescription of the current data does not apply.
   ------------------------------------------------------------
   FCC-ee projection: measurement errors (absolute) from the FCC Feasibility
     Study Report, arXiv:2505.00272v1, Table 2: (0.25, 0.30)e-6 statistical
     and systematic at R_b = 0.21588 (the relative 1.2 and 1.6 ppm of Table 5
     of the FCC note for the 2026 European Strategy, DOI 10.17181/n2emg-43f06,
     would be 10.6% larger in total); theory errors from arXiv:2609.18607.
   ============================================================ *)

RegisterObs["Rb", <|"Label" -> "Rb", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.21588}, "NLO" -> {0.21588}, "best" -> {0.21588}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {0.21588}, "StatErr" -> {2.5*^-7}, "SystErr" -> {3.*^-7}|>, "FCCee2" -> <|"Central" -> {0.21588}, "StatErr" -> {2.5*^-7}, "SystErr" -> {3.*^-7}, "ThErr" -> {9.66*^-6}|>, "FCCee1" -> <|"Central" -> {0.21588}, "StatErr" -> {2.5*^-7}, "SystErr" -> {3.*^-7}, "ThErr" -> {4.41*^-5}|>, "FCCee0" -> <|"Central" -> {0.21588}, "StatErr" -> {2.5*^-7}, "SystErr" -> {3.*^-7}, "ThErr" -> {4.83*^-5}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "Rb", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
