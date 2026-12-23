(* ============================================================
   Observables/Current/ZandWpole_ee/Z_pole/SigmaZ.m
   Hand-curated EWPO entry. Convention: T = SM + Shift, additive.
   WCs dimensionless (Lambda = 1 TeV implicit).
   PDG 2025 SM default + SMValueAlt (arXiv:2103.12074) Legacy
   overlay; intrinsic SM theory error as ThErr (ThErrAlt = 0 for Legacy).
   ------------------------------------------------------------
   Reference (data): the LEP lineshape combination as revised by P. Janot
     and S. Jadach, Phys. Lett. B 803 (2020) 135319, arXiv:1912.02067,
     Table B.13 (non-universal fit; the corrected Bhabha luminosity), with
     its correlation matrix (block Z1-LEP). The original combination is
     arXiv:hep-ex/0509008, Phys. Rept. 427 (2006) 257. m_Z, the ninth
     parameter of that fit, is not an observable here: the eight values
     and their matrix are the marginal over it.
   Reference (SM value): PDG 2025 (rpp2025-rev-standard-model).
   Theory error: the intrinsic (missing-higher-order) error of the SM
     prediction, arXiv:1906.08815 (Dubovyk et al.), Table 8. The uncertainty
     in PDG's Table 10.3 is not used, since it contains the errors of the
     inputs.
   ============================================================ *)

RegisterObs["SigmaZ", <|"Label" -> "SigmaZ", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole", "Subclasses" -> {"Z_pole"}, "NBins" -> 1, "SMValue" -> <|"LO" -> {41.492}, "NLO" -> {41.492}, "best" -> {41.492}|>, "Scale" -> {91.1876}, "CorrMat" -> {{1.}}, "ThCorrMat" -> {{1.}}, "Measurements" -> <|"LEP" -> <|"Central" -> {41.4807}, "ExpErr" -> {0.0325}, "ThErr" -> {0.006}, "ThErrAlt" -> {0.}|>|>, "BSMShift" -> Lookup[BSMShiftTable, "SigmaZ", <|"LO" -> <|"Linear" -> ConstantArray[0, 1], "Quadratic" -> ConstantArray[0, 1]|>|>], "SMValueAlt" -> <|"LO" -> {41.4842}, "NLO" -> {41.4842}, "best" -> {41.4842}|>|>];
