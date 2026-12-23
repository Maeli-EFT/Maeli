(* ============================================================
   Datasets/Current/ZandWpole_ee/LEP.m -- LEP+SLD blocks
   All blocks are tagged Era=Current, Class=ZandWpole_ee.
   Sources of the correlation matrices:
     Z1  P. Janot and S. Jadach, Phys. Lett. B 803 (2020) 135319,
         arXiv:1912.02067, Table B.13 (the revised non-universal LEP
         lineshape fit; the m_Z row and column left out: the eight
         observables are the marginal over m_Z).
     Z2, Z4  the LEP/SLD heavy-flavor fit, arXiv:hep-ex/0509008,
         Table 5.11 (its 4x4 and 2x2 diagonal submatrices).
     Z3  SLD, ibid. Table 3.6.
   The four non-trivial block matrices are those of Table VII of
   L. Allwicher et al., arXiv:2302.11584v3; the grouping into blocks
   follows Table 1 of V. Breso-Pla, A. Falkowski and M. Gonzalez-Alonso,
   arXiv:2103.12074v1. Not kept:
   the SLC polarization correlations of the combined A_l with A_b and A_c
   (+0.09, +0.05; hep-ex/0509008v3, Sec. 7.1), whose translation to the
   individual lepton rows is not unique. Two more published correlations
   are not kept:
     (a) the rectangle of Table 5.11 between {R_b, R_c, A_FB^b, A_FB^c}
         and A_b: -0.08, +0.04, +0.06, -0.02, and A_c: +0.04, -0.06,
         +0.01, +0.04 (blocks Z2, Z4); with it the LEP chi^2 at the SM
         point is lower by 0.137. That fit has A_FB^b = 0.0992; PDG 2025
         (and this registry) quote 0.0996 +- 0.0016, for which no joint
         covariance was published.
     (b) rho(A_e, A_tau) = +0.012 of LEP tau polarization, ibid.
         Eqs. (4.9)-(4.10) (block ZUC-LEP); +0.010 on the chi^2 if added.
   ============================================================ *)

(* Z1: GamZ, SigmaZ, Re, Rmu, Rtau, AeFB, AmuFB, AtauFB *)
corrZ1LEP = {
  { 1.    , -0.3249, -0.0110,  0.0079,  0.0059,  0.0071,  0.0020,  0.0013},
  {-0.3249,  1.    ,  0.1138,  0.1391,  0.0987,  0.0015,  0.0035,  0.0018},
  {-0.0110,  0.1138,  1.    ,  0.0694,  0.0464, -0.3704,  0.0197,  0.0132},
  { 0.0079,  0.1391,  0.0694,  1.    ,  0.0696,  0.0013,  0.0121, -0.0030},
  { 0.0059,  0.0987,  0.0464,  0.0696,  1.    ,  0.0029,  0.0012,  0.0093},
  { 0.0071,  0.0015, -0.3704,  0.0013,  0.0029,  1.    , -0.0242, -0.0202},
  { 0.0020,  0.0035,  0.0197,  0.0121,  0.0012, -0.0242,  1.    ,  0.0464},
  { 0.0013,  0.0018,  0.0132, -0.0030,  0.0093, -0.0202,  0.0464,  1.    }};

corrZ2LEP = {
  { 1.  , -0.18, -0.10,  0.07},
  {-0.18,  1.  ,  0.04, -0.06},
  {-0.10,  0.04,  1.  ,  0.15},
  { 0.07, -0.06,  0.15,  1.  }};

corrZ3SLD = {
  {1.   , 0.038, 0.033},
  {0.038, 1.   , 0.007},
  {0.033, 0.007, 1.   }};

corrZ4SLD = {
  {1.  , 0.11},
  {0.11, 1.  }};

(* The current Z/W-pole blocks, selected by GetObservables["Current", "ZandWpole_ee"]. *)
DatasetRegistry["LEP"] = {
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "ZUC-LEP",
     "Observables" -> {"AeLR", "AtauLR"}, "Experiment" -> "LEP" |>,
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "ZUC-SLD",
     "Observables" -> {"AsLR"}, "Experiment" -> "SLD" |>,
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z1-LEP",
     "Observables" -> {"GamZ", "SigmaZ", "Re", "Rmu", "Rtau", "AeFB", "AmuFB", "AtauFB"},
     "Experiment" -> "LEP", "CorrMat" -> corrZ1LEP |>,
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z2-LEP",
     "Observables" -> {"Rb", "Rc", "AbFB", "AcFB"},
     "Experiment" -> "LEP", "CorrMat" -> corrZ2LEP |>,
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z3-SLD",
     "Observables" -> {"AeLR", "AmuLR", "AtauLR"},
     "Experiment" -> "SLD", "CorrMat" -> corrZ3SLD |>,
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "Z4-SLD",
     "Observables" -> {"AbLR", "AcLR"},
     "Experiment" -> "SLD", "CorrMat" -> corrZ4SLD |>,
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "W_pole",
     "Subclasses" -> {"W_pole"}, "Name" -> "WUC-LEP",
     "Observables" -> {"MW", "GamW"}, "Experiment" -> "LEP" |>,
  (* WUC-LEP: the name and the key "LEP" are kept for compatibility; the
     data are the preliminary hadron-collider combination of arXiv:2506.01887
     (m_W) and the PDG 2024 W listing (Gamma_W): see MW.m, GamW.m. *)
  (* A_s^FB (PDG 2025, 0.0976 +- 0.0114): uncorrelated singleton --
     the LEP-EWWG corrZ matrices don't extend to A_s^FB, so it carries
     no cross-correlation with the b/c-FB (Z2) block. *)
  <| "Era" -> "Current", "Class" -> "ZandWpole_ee", "Subclass" -> "Z_pole",
     "Subclasses" -> {"Z_pole"}, "Name" -> "AsFB-LEP",
     "Observables" -> {"AsFB"}, "Experiment" -> "LEP" |>
};