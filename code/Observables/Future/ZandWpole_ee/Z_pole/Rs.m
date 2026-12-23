(* ============================================================
   Observables/Future/ZandWpole_ee/Z_pole/Rs.m
   Hand-curated EWPO entry: Rs = Gamma_s/Gamma_had. SM value 0.21984 from
   our closed-form SM source (the partial widths of arXiv:1906.08815,
   Dubovyk et al.) at the PDG 2025 inputs.
   Future only (Rs was never a precision observable at LEP/SLD); a block of
   its own (Z7), uncorrelated with the other pole observables.
   Convention: T = SM + Shift, additive. WCs dimensionless (Lambda = 1 TeV
   implicit).
   ------------------------------------------------------------
   FCC-ee exp errors = Rs x (stat 2.5e-6, syst 11e-6), relative errors of
     the FCC note for the 2026 European Strategy (DOI 10.17181/n2emg-43f06),
     Table 5, and of the FCC Feasibility Study Report, arXiv:2505.00272.
   Theory errors (FCCee0 to FCCee2): no strange-specific estimate exists, so
     Rs x [relative SM-prediction error of Rc (+) relative extraction error
     of Rb], from arXiv:2609.18607.
   ============================================================ *)

RegisterObs["Rs", <|"Label" -> "Rs", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {0.21984}, "NLO" -> {0.21984}, "best" -> {0.21984}|>, "Scale" -> {91.1876}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"FCCee3" -> <|"Central" -> {0.21984}, "StatErr" -> {2.5*^-6*0.21984}, "SystErr" -> {11.*^-6*0.21984}|>, "FCCee2" -> <|"Central" -> {0.21984}, "StatErr" -> {2.5*^-6*0.21984}, "SystErr" -> {11.*^-6*0.21984}, "ThErr" -> {9.51*^-6}|>, "FCCee1" -> <|"Central" -> {0.21984}, "StatErr" -> {2.5*^-6*0.21984}, "SystErr" -> {11.*^-6*0.21984}, "ThErr" -> {4.49*^-5}|>, "FCCee0" -> <|"Central" -> {0.21984}, "StatErr" -> {2.5*^-6*0.21984}, "SystErr" -> {11.*^-6*0.21984}, "ThErr" -> {4.66*^-5}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "Rs", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>]|>];
