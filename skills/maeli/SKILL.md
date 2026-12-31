---
name: maeli
description: "Use Maeli, a Mathematica package that builds chi^2 likelihoods for global fits of SMEFT Wilson coefficients (Warsaw basis, DsixTools names, symmetric flavor basis) to electroweak precision data, e+e- data above the Z pole, LHC Higgs and top data, current and projected (HL-LHC, FCC-ee). Use when asked to build a Maeli likelihood, bound or fit Wilson coefficients with it, turn the matching result of a BSM model into a limit, run coefficients between scales, impose a flavor symmetry, or let the SM input parameters float."
---

# Maeli

Maeli ("A Mathematica EFT Likelihood") builds the $\chi^2$ of a choice of measurements as a function of
dimension-six SMEFT Wilson coefficients, and provides fast evaluation, single-coefficient bounds, regions in a
plane, renormalization-group running, exact flavor symmetries and floating SM input parameters on top of it.

This file says how to use it correctly. It is plain text for any assistant or person; nothing in it needs a
particular tool. Paths below start at the root of the Maeli repository (this file is `skills/maeli/SKILL.md`
in it). The full reference is `docs/UserGuide.md`; `docs/DataSources.md` says where
every number comes from, and `docs/PhysicsNotes.pdf` how the predictions were computed and checked. [reference.md](reference.md), next to this file, lists the
functions and the errors met most often.

## Running it

Fresh numbers need the Maeli repository and a Wolfram kernel (Mathematica 12.1 or later; 15.0 was used for the numbers here).
Without a kernel you can still write the script for the user; then say that the numbers quoted in this file are
its examples, not results of the user's run.

- **Installing and updating.** One line installs the current release into the Wolfram Applications folder:
  `Import["https://raw.githubusercontent.com/Maeli-EFT/Maeli/main/install.wl"]`.
  It asks in a notebook before it replaces an installed copy (kept as `Maeli.previous`; from the copy kept there
  before only Maeli's own files are deleted, anything else (symbolic links included) is kept, normally in `Maeli.previous-<date>`,
  and the installer prints where); a script that replaces an installed
  copy must first set ``MaeliInstaller`$Options = {"Overwrite" -> True}`` (also `"Directory" -> "/path/to/Maeli"`).
  Ask the user before you install or update anything: an update can change the numbers of their fits. Tell them to keep
  their notebooks outside the folder of Maeli. `MaeliCheckForUpdate[]` reports a newer release
  and installs it only on request; restart the kernel afterwards. Older releases are not offered.
- **Loading.** Installed, the repository is a folder named `Maeli` in
  `FileNameJoin[{$UserBaseDirectory, "Applications"}]` (by the installer, a `git clone`, or the GitHub ZIP with
  `Maeli-main` renamed to `Maeli`); anywhere else, give `Get` the full path to `Maeli.m`. Load it in a statement of its own
  at the top, before any line that names a Maeli function: a name read before the package defines it (those of
  the running, such as `MaeliEvolve`, are the ones at risk) can stay unevaluated.

```mathematica
Get["Maeli/Maeli.m"];
$MaeliVersion  (* the version, a string *)
```

- **Version.** This file describes the copy of Maeli that contains it. The first lines of the load output name the
  version.
- **Reference pages.** With Maeli in Wolfram Applications (or a copy loaded with its full path), select a symbol and choose Find Selected Function in the Help menu (F1 on Windows and Linux). Choose MaeliHelp if several packages use the same name.
- **Scripts.** Run with `WolframKernel -script file.wl` (on macOS
  `/Applications/Wolfram.app/Contents/MacOS/WolframKernel`) or `wolframscript -file file.wl`. A script shows
  only what it prints: wrap the result in `Print`. In a notebook each cell shows its value.
- **The code blocks below run in order in one kernel**: later blocks use what earlier ones define (`lep`,
  `top`). In a fresh process, repeat the lines a block needs. They use the plain symbols `f`, `g`, `k`, `L`,
  `M`, `X` and the coefficient names: these must not have values.
- **Check that a run succeeded; the exit code does not tell.** A wrong input makes Maeli print a line that
  contains `ERROR` (with the reason, often with "did you mean ...") and, in most cases, abort: a script run
  with `WolframKernel -script` then ends at that point and still exits with code 0. Some failures do not
  abort: the call prints a Wolfram message (`Name::tag: ...`) or an `ERROR` line, returns `$Failed`, and the
  script goes on. So after every run: (1) search the output for `ERROR` and for Wolfram messages, (2) check
  that each result is a number or a list of the expected shape, not `$Failed` or an unevaluated call, (3)
  print a last line of your own (e.g. `Print["DONE"]`) and check that it is there. Read the NOTE and WARNING
  lines too: a WARNING says that the result may not be what was asked for.
- Loading prints the version and where to start (`PrintDatasetSummary[]` prints a census of
  the data). `Block[{Print}, Get[...]]` hides it, but do not hide the output of later calls. Build a likelihood once, outside any loop, and evaluate it with the accessors below.

## Conventions: read before entering any number

- **Units.** Coefficients are dimensionless with $\Lambda = 1$ TeV: `CHD -> 1` means
  $C_{HD}/\Lambda^2 = 1\thinspace \mathrm{TeV}^{-2}$. A model with $C = g^2/M^2$ gives the value directly with $M$ in TeV. Scales given to the
  running (`"HiScale"`, `MaeliEvolve`) are in GeV.
- **Basis: Warsaw, DsixTools' names, and the SYMMETRIC flavor basis, not the WCxf one.** Every prediction in
  Maeli is written in terms of the coefficients of DsixTools' symmetric flavor basis (`CHD`, `CHWB`,
  `CHl3[1, 1]`, `Cqq1[1, 1, 3, 3]`, `CuG[3, 3]`), and so are `lik["Variables"]`, the bounds and the running.
  WCxf (flavio, smelli, wilson, many matching results) uses a basis of "independent" coefficients. The two
  differ for the four-fermion operators with two identical currents, `Cll`, `Cqq1`, `Cqq3`, `Cuu`, `Cdd`,
  `Cee`, by the multiplicity $m$ of the index combination:
  - a **value** from a WCxf source is entered as $C_{\rm sym} = C_{\rm ind}/m$: `FromWCxf` does it
    (block below), `ToWCxf` the reverse;
  - a **prediction** $a_{\rm ind}\thinspace C_{\rm ind}$ from such a source becomes $a_{\rm sym} = m\thinspace a_{\rm ind}$;
  - $m = 2$ for `Cll`, `Cqq1`, `Cqq3`, `Cuu`, `Cdd` when the two index pairs differ (e.g. `Cll[1, 2, 2, 1]`,
    `Cqq1[1, 1, 3, 3]`), $m = 1$ when they are the same (`Cll[1, 1, 1, 1]`); for `Cee` $m$ is 4, 2 or 1
    (`Cee[1, 1, 2, 2]`: 4; `Cee[1, 1, 1, 1]`: 1); $m = 1$ for every other operator.
  - The names agree: WCxf keeps the same component of each set as Maeli (WCxf's `ll_1221` is `Cll[1, 2, 2, 1]`;
    `Cll[2, 1, 1, 2]` is a name in neither). Only the values differ.
  - A matching result already given in the symmetric basis (e.g. by DsixTools) is entered as it is. When a
    source does not say which basis it uses, find out: a factor 2 in `Cll[1, 2, 2, 1]` can change a limit on a
    mass by 10%.

`FromWCxf` and `ToWCxf` take a list of rules (or one rule, or an Association) with Maeli's names; a value may be
a number or an expression (a matching rule), and a name that is not a coefficient (`SMP["dmt"]`, a symbol of
yours) is passed on unchanged. A name that is not a component (`Cll[2, 1, 1, 2]`), a flavor parameter or a
string is an ERROR.

```mathematica
Last /@ FromWCxf[{Cll[1, 2, 2, 1] -> 0.02, Cee[1, 1, 2, 2] -> 0.04, SMP["dmt"] -> 0.001}]  (* {0.01, 0.01, 0.001} *)
```

The factors $m$ of a few components:

```mathematica
Last /@ ToWCxf[{Cll[1, 2, 2, 1] -> 1, Cll[1, 1, 1, 1] -> 1, Cee[1, 1, 2, 2] -> 1, Cee[1, 1, 1, 2] -> 1, CHl3[1, 1] -> 1}]  (* {2, 1, 4, 2, 1} *)
```

- **Sign convention.** $D_\mu = \partial_\mu + i g A_\mu$ (as the Warsaw-basis paper, WCxf and DsixTools).
  Codes with $D_\mu = \partial_\mu - i g A_\mu$ (e.g. SMEFTatNLO, dim6top) have the opposite sign for operators
  with one or three field strengths: $C_W$, $C_G$ and the dipoles (e.g. $c_{tG} = -C_{uG}^{33}/g_s$).
- **What the data depend on.** Real, CP-even coefficients only. The prediction is
  $T = \mathrm{SM} + \sum_i L_i c_i + \sum_{ij} Q_{ij} c_i c_j$: the linear and quadratic terms of the stored
  prediction (for a rate, the dimension-six amplitude squared; for a normalized shape or a ratio, its expansion
  to second order). The default, `"EFTtruncation" -> "Linear"`, keeps the strict order $1/\Lambda^2$ (the
  $L$ terms); `"EFTtruncation" -> "Quadratic"` adds the $Q$ terms, an incomplete order $1/\Lambda^4$. Say which
  one a result uses. Every class of data has predictions with quadratic terms (for the Z/W pole at tree level);
  only $m_W$, the top-threshold scan and the Z-pole angular ratios have none. A saved likelihood keeps the truncation it was built with. With the linear default a coefficient
  that enters only squared is not a variable, and the $\chi^2$ on a line of coefficients is a parabola, with one
  allowed interval (unless an override of your own is not linear).
- **Perturbative order.** `"PertOrder" -> "NLO"` (default) takes for each observable its `"NLO"` entry where
  one exists and its `"LO"` entry otherwise (an `"LO"` entry is the leading order of that process, which for
  di-Higgs is itself a loop). One-loop SMEFT predictions exist for the Z/W-pole observables, where today's pole
  data then depend on 178 coefficients instead of 23, and for the FCC-ee $ZH$ block (228 instead of 51; below).
  An `"NLO"` shift (`BSMShift[obs]`) is the full shift, tree
  level included, not the one-loop increment.
- **Confidence levels.** Maeli's defaults are $\Delta\chi^2 = 4$ for one coefficient (`SingleOperatorBounds`;
  two standard deviations, 95.45%) and 5.99 for a plane (`DeltaChi2Plot`; 95% for two parameters). Exactly 95%
  for one parameter is 3.84 two-sided and 2.71 one-sided; 1 is 68%. A bound $|C| \lt c$ is quoted as the scale
  $\Lambda = 1\thinspace \mathrm{TeV}/\sqrt{c}$. With every limit state three things: the threshold, the number of
  parameters, and the point $\Delta\chi^2$ is counted from (below).
- **Symbols.** The coefficients are ordinary symbols in the context that is current when Maeli is loaded
  (normally ``Global` ``). If a package that defines the same names (DsixTools) is loaded first, they are that
  package's symbols, and a name typed in another context is not a variable of the likelihood (ERROR "did you
  mean ..."). When in doubt, take the symbols from `lik["Variables"]`.

## The data

A tree **era → class → subclass → block → observable**. The era is `"Current"` (measurements) or `"Future"`
(projections: with the default options their central values are the SM predictions, so $\chi^2 = 0$ at the SM
point). A block is a set of observables with correlated uncertainties; a likelihood is a list of blocks.

| Class | Subclasses | Current | Future |
|---|---|---|---|
| `ZandWpole_ee` | `Z_pole`, `W_pole`, `angular_ratios` | LEP / SLD pole data, $m_W$, $\Gamma_W$ | FCC-ee, four theory scenarios |
| `Higgs_LHC` | `signal_strength`, `HH` | ATLAS, CMS signal strengths; di-Higgs | HL-LHC |
| `Top_LHC` | `tt`, `4top`, `single_top`, `ttbb` | CMS $t\bar t$, four tops, single top, $t\bar tb\bar b$ | HL-LHC |
| `AbovePole_ee` | `difermion`, `eeWW`, `W_branching`, `tt_threshold`, `Higgs` | LEP2 $f\bar f$, $W$ pairs, $W$ branching fractions | FCC-ee $f\bar f$, $W$ pairs, threshold scan, $ZH$ (`Higgs`) |

```mathematica
GetObservables["Current", "Top_LHC", {"tt", "4top"}];  (* class and subclasses *)
GetObservables["Future", "ZandWpole_ee", {"Z_pole", "W_pole"}, EWPOTheory -> "S0"];
Length[GetObservables["Current", "ZandWpole_ee", All, "Z1-LEP"]]  (* 1 *)
```

Rules that prevent counting data twice, losing correlations or comparing the wrong things:

- **Select whole blocks.** Give era, class, subclass and, if needed, the block name (fourth argument, as in the
  last line above), and leave the observable level at `All`. Naming observables (fifth argument) takes them out
  of their blocks and drops their correlations, with a WARNING, even when every observable of a block is named:
  for the block `Z1-LEP` the $\chi^2$ at the SM point changes from 7.56 to 8.15.
- **One future scenario per likelihood.** Future Z/W-pole data are FCC-ee projections in four
  theory-uncertainty scenarios (`EWPOTheory -> "S1"`, default; `"S0"` conservative, `"S2"` aggressive, `"S3"` no
  theory errors). Selecting one observable under two scenarios is an
  ERROR. S3 alone also holds the Z-pole angular ratios: to compare scenarios on the same observables, select
  the subclasses `{"Z_pole", "W_pole"}`.
- **A projection replaces the measurement it projects.** An HL-LHC block contains the Run 2 data of the
  measurement it projects. Current and Future LHC blocks (`Top_LHC`, `Higgs_LHC`; also across
  the two, e.g. Current `Top_LHC` with Future `Higgs_LHC`) in one likelihood, one merge or one `"Combine"` are an ERROR; build the two eras as separate
  likelihoods and show them side by side. $e^+e^-$ data of both eras (LEP/SLD with FCC-ee) and LHC data
  of one era with $e^+e^-$ data of the other may be combined. `MergeLikelihoods` also refuses a block, or a
  measurement, present in two inputs.
- `lik["Variables"]` lists the coefficients a likelihood depends on; a coefficient that is not there is not
  constrained by those data (at that order, without running).

**The FCC-ee $e^+e^- \to ZH$ block** (Future, class `AbovePole_ee`, subclass `Higgs`): one
observable, `FCCee_ZH_Higgs`, with 22 bins (240 GeV, then 365 GeV: the inclusive $\sigma(ZH)$, then
$\sigma(ZH)\times{\rm Br}$ for $b\bar b$, $c\bar c$, $s\bar s$, $gg$, $\tau\tau$, $\mu\mu$, $WW^{\ast}$, $ZZ^{\ast}$,
$\gamma\gamma$, $Z\gamma$), each a ratio to the SM. One block per scenario, `eeZH-FCCee0` to `eeZH-FCCee3`
(theory errors: S0 conservative, S1 and S2 aggressive, S3 none). `"PertOrder" -> "LO"` is tree
level to second order in the coefficients; `"NLO"` (default) adds the one-loop terms, linear in the
coefficients, and many more coefficients enter:

```mathematica
zhData = GetObservables["Future", "AbovePole_ee", "Higgs", EWPOTheory -> "S1"];
zh = BuildLikelihood["ZH", zhData];
zhLO = BuildLikelihood["ZH, LO", zhData, "PertOrder" -> "LO"];
{Length[zh["Variables"]], Length[zhLO["Variables"]]}  (* {228, 51} *)
```

These are the coefficients with a linear term (the default truncation); with `"EFTtruncation" -> "Quadratic"`
229 and 53. A whole-class selection `GetObservables["Future", "AbovePole_ee"]` includes it (228 coefficients at
NLO, 60 without it; 247 and 90 with the quadratic terms). With the quadratic terms and the block alone at NLO
three lines have a second allowed interval far from zero, near the point where a coupling changes sign
($C_{eH}^{22}$, $C_{eH}^{33}$, $C_{uG}^{33}$; in S0 also $C_{uH}^{22}$; more lines at LO); quote the interval
around zero, as the default `"Region" -> "SM"` does:

```mathematica
zhQ = BuildLikelihood["ZH, quadratic", zhData, "EFTtruncation" -> "Quadratic"];
First[SingleOperatorBounds[zhQ, {CeH[3, 3]}, "Details" -> True]]["Intervals"]  (* {{-0.000917, 0.000921}, {0.4626, 0.4643}} *)
```

The block has no $W$ fusion ($e^+e^- \to \nu\bar\nu H$) and no $H \to$ invisible. In S0 the conservative
excess of its theory errors is stored as shared systematics of the block: `"ThErrScale"` and a `"DataOverrides"`
of the theory errors act on the aggressive part only, and an isolated observable or the pull rows leave the
shared part out.

What the data do not contain (details in `docs/DataSources.md` and `docs/PhysicsNotes.pdf`); say so when a
result leans on it:

- **Order of the predictions.** The LHC and above-pole predictions are leading order, apart from a few
  one-loop terms (`PhysicsNotes.pdf` says which) and the FCC-ee $ZH$ block, whose `"NLO"` entry has the
  one-loop terms, linear in the coefficients.
- **Higgs signal strengths are a truncated ratio.** Production $\times$ decay / total width is expanded to
  second order in the coefficients (to first order with the default linear truncation). With
  `"EFTtruncation" -> "Quadratic"`, far from zero this makes a few lines show a second allowed interval that
  the unexpanded ratio does not have (e.g. $C_{dH}^{33}$ with today's data near $-0.4$): quote the interval around zero, as the default `"Region" -> "SM"`
  does.
- **Blocks are independent of each other.** Correlations exist only inside a block. Some blocks come from the
  same events and are still treated as independent: the three CMS $t\bar t$ distributions, and in scenario S3
  the Z-pole angular ratios and the lepton forward-backward asymmetries.
- **Theory errors of the projections are scenario choices.** Pole data: S0 to S3. Above the pole: the FCC-ee
  $f\bar f$ and $W$-pair blocks have theory errors in S0 only, the threshold scan in S0 and S1, the $ZH$ block
  in S0 (conservative), S1 and S2 (aggressive), the $W$ branching fractions in none. Quote the scenario with
  every projected bound.

## The basic workflow

```mathematica
lep = BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]];
Length[lep["Variables"]]  (* 178 *)
```

```mathematica
lep["Chi2"] /. Thread[lep["Variables"] -> 0]  (* 20.12 *)
```

`lik["Chi2"]` is the symbolic $\chi^2$. For anything repeated (scans, minimization) use the numerical
accessors, which read `lik["Arrays"]` and treat every unlisted coefficient as 0:

```mathematica
f = Chi2Function[lep, {CHD, CHWB}];  (* a function of two numbers *)
f[0.005, -0.002] - f[0., 0.]  (* 0.137 *)
Chi2Function[lep, {CHD, CHWB}, {0.005, -0.002}]  (* 20.26 *)
```

The second form takes the point as the third argument, as `Chi2Gradient` and `Chi2Hessian`
do. `Chi2Hessian[lik, vars]` without a point is the matrix itself when the $\chi^2$ is quadratic in `vars` (the
linear truncation) and a function otherwise: in a script write `Chi2Hessian[lik, vars, point]`, a matrix in
every case.

For a large likelihood the symbolic $\chi^2$ is not written (`lik["Chi2"]` is `Missing["NotBuilt"]`, with a
NOTE, when its estimated size exceeds a million terms, or with `"SymbolicChi2" -> False`); the accessors and
everything below still work.

**One coefficient at a time** (all others at 0, not profiled):

```mathematica
b = SingleOperatorBounds[lep, {CHD, CHWB, CHl3[1, 1]}];
Flatten[{#["Interval"], #["EffScale"]}] & /@ Values[b]  (* {{-0.0124, 0.00574, 8.98}, {-0.00523, 0.00236, 13.8}, {-0.0150, 0.00359, 8.16}} *)
```

- **Where it counts from.** With the default `"Region" -> "SM"` the reference is the lowest $\chi^2$ in the
  region connected to the SM point (where $\chi^2 \lt \chi^2_{\rm SM} + \Delta$), and the interval quoted is the
  allowed interval that contains zero; when none does (zero excluded, or zero in a gap between two allowed
  intervals), it is the outermost edges of the allowed intervals in that region, which then span an excluded
  gap. A deeper minimum behind a barrier is ignored: for `CHB` with today's Higgs data and the
  quadratic terms the reference is 66.76, the global minimum on the line 64.94; with the
  linear default the line has a single minimum, 66.76. `"Region" -> "Global"` counts from the global
  minimum and quotes the outermost edges. With `"Details" -> True`, `"Intervals"` lists every allowed interval under
  either choice. The default result is short: per coefficient `"Interval"`, `"EffScale"`
  (TeV, the weaker edge), `"Observables"` (lower, upper edge) and `"Status"` only when the bound is not plain.
- **Read `#["Status"]`** (absent when `"ok"`). `"ok"`: one allowed interval, containing 0. `"disjoint"`: more than one
  interval; `"Interval"` can then span an excluded gap, even around zero (the $W$ branching fractions with the quadratic
  terms: `CeW[3, 3]` gives $[-5.23, 5.23]$, allowed only on $[-5.23, -1.97]$ and $[1.97, 5.23]$): quote the allowed
  set from `"Intervals"` (`"Details" -> True`). `"zero excluded"`: the quoted interval does not contain 0. `"domain edge"`:
  an edge is where a rule stops being real, not a limit from the data.
- `#["Observables"]` (the lower and the upper edge, `None` at an end at infinity; `#["Observable"]`, the weaker edge, in the rows of `"Details" ->
  True`) names the observable whose $\chi^2$ rises most at the edge; `"RankBy" -> "Shift"` names the most sensitive one whatever the data. It is an attribution, not
  the result of a fit without that observable. It is the observable's label (a string that displays
  typeset in a notebook) and, for an observable of several bins, names the bin: a Higgs production-decay cell,
  an FCC-ee $ZH$ channel, a single-top measurement, a LEP2 energy; ranges of an angle, a mass or a rapidity only
  with `"Bins" -> All`; `"Bins" -> None` names the observable only. `ObservableLabel[s, "Text"]` (or `"TeX"`)
  converts such a string.
- `BoundTable[{lik1, lik2}, coefficients]` shows several likelihoods side by side, with the same rules.

**Regions in a plane** (the other coefficients at 0): `DeltaChi2Plot[{lik1, lik2}, {c1, min, max}, {c2, min,
max}]`, at $\Delta\chi^2 = 5.99$ by default (option `"DeltaChi2"`), each likelihood counted from its own
reference minimum. With the default `"Region" -> "SM"` that is the lowest $\chi^2$ in the region connected to
the SM point (where $\chi^2 \lt \chi^2_{\rm SM}$ + the largest `"DeltaChi2"`), as for the bounds: for `CHB`
and `CHW` with today's Higgs data and the quadratic terms 64.90, while the global minimum, 63.52, is a second
well behind a barrier (with the linear default the plane has a single minimum).
`"Region" -> "Global"` counts from the global minimum in the plane; say which you used. `"Combine" -> True`
adds the region of the sum. `DeltaChi2[...]` (same arguments) returns the reference minimum, the expression
$\chi^2 - \chi^2_{\min}$, `"Region"` (the rule used) and `"OtherMinima"` (wells outside the SM side below
the level) instead of a figure.

**Several data sets:** `Join` their blocks before building, or merge built likelihoods:

```mathematica
top = BuildLikelihood["top", GetObservables["Current", "Top_LHC"]];
Values[#["EffScale"] & /@ SingleOperatorBounds[top, {CuG[3, 3], Cqq3[1, 1, 3, 3], CHq3[3, 3]}]]  (* {1.28, 3.59, 1.27}: linear, the default *)
```

With `"EFTtruncation" -> "Quadratic"` the same scales are 1.36, 3.70 and 1.28 TeV, and the likelihood depends on 130
coefficients instead of 77: the others enter these data only squared.

```mathematica
both = MergeLikelihoods[{lep, top}, "Name" -> "LEP + top"];
Length[both["Variables"]]  (* 198 *)
```

## Recipes

### A model to a limit

The matching gives coefficients as functions of the model's parameters, in the symmetric basis (Conventions;
rules in WCxf values go through `FromWCxf` first).
Without running, substitute them:

```mathematica
(* a heavy state that gives only C_HD = -k^2/M^2 at its mass, M in TeV *)
s = Chi2Slice[lep, {CHD -> -k^2/M^2}];  (* the chi2 of the model, a formula in k and M *)
M /. NSolve[(s - Chi2Slice[lep, {}] /. k -> 1) == 4 && M > 0, M, Reals]  (* {8.78} *)
```

**Say what the limit means.** Here $\Delta\chi^2 = 4$ is counted from the SM point, to which the model tends
for large $M$. Counted from the minimum along the model's line the same limit is 8.98, because these data are
not exactly at the SM point; with 3.84 or 2.71 in place of 4 it moves again. A limit on a mass is the edge of
the allowed region that extends to large $M$: check that $\Delta\chi^2$ is above the threshold just below the
root and stays below it above, and bracket the root rather than trust one starting point.

`DeltaChi2Plot[lik, {M, 1, 20}, {k, 0.1, 3}, "Model" -> {CHD -> -k^2/M^2}]` draws the allowed region of a
mass-coupling plane at $\Delta\chi^2 = 5.99$. Its reference is the lowest $\chi^2$ among the plotted rectangle
(`"MinimumRegion"` changes the region searched) and the SM point, so it can lie outside the rectangle;
`"Minimum" -> "SM"` fixes it at the SM point.

**With running** from the matching scale to the scales of the measurements: give the matching to
`BuildLikelihood` with `"Model"` (the coefficients at the matching scale as expressions in the model's
parameters) and the matching scale as `"HiScale"`, in GeV. The likelihood is then a function of the parameters.
EVERY coefficient the matching generates must be a rule (with a flavor symmetry: a parameter of the symmetry): one
that is not is zero at the high scale, without a message, so a forgotten one is silently left out of the model.
Maeli runs at two loops by default (`"RGLoopOrder" -> 1` for one loop), in a flavor basis that is down-aligned at
$m_Z$, with real coefficients at the high scale. With the mass as the scale (`"HiScale" -> M`) the likelihood is
built once and a mass scan is cheap:

```mathematica
(* a model that gives C_HD = -2 k^2/M^2 and C_Hbox = -k^2/(2 M^2) at the scale M; M in GeV, coefficients in TeV^-2 *)
data = Join[GetObservables["Current", "ZandWpole_ee"], GetObservables["Current", "Higgs_LHC"]];
model = BuildLikelihood["pole + Higgs", data, "HiScale" -> M,
  "Model" -> {CHD -> -2 k^2 (1000/M)^2, CHbox -> -k^2/2 (1000/M)^2}];
limit[kv_] := First[SingleOperatorBounds[model, {M}, "Fixed" -> {k -> kv}][M]["Interval"]]/1000;
limit /@ {0.5, 1., 2.}  (* {5.41, 10.6, 20.8} *)
```

Bounding a parameter without a default value (a mass, which cannot be 0 in the rules) gives a lower limit, with
the SM at infinite mass as the reference: $\Delta\chi^2$ (default 4) is counted from the lowest $\chi^2$ on the
line above the limit, here 0.54 below the SM point near 20 TeV ($k = 1$), and the first edge of `"Interval"` is the edge
of the allowed range that reaches large $M$ (the second is `Infinity`; the model must vanish at the top of the search range
`"MassRange"`, default `{250., 2.5*^19}` in the units of the parameter, else an ERROR). Quote the first edge only when no
`"Status"` is given. `"below range"`: the allowed values reach the bottom of the search range and the first edge is that
bottom, not a limit (the second edge can still be `Infinity`): lower `"MassRange"` and repeat; with a mass in TeV always
give the range, e.g. `"MassRange" -> {0.25, 2.5*^16}`. `"zero excluded"`: the data exclude the SM on that line and the
allowed values are a finite window. `"disjoint"`: several intervals, in `"Intervals"` (with `"Details" -> True`).
`"domain edge"`: the rules are not real below that mass, no limit
from the data.
Counted from the SM point instead, the
limit at $k = 1$ is 10.4 TeV: say which you quote. The other parameters must be in `"Fixed"` (a mass has no default
value, a coupling is 0 when not given). `Chi2Function[model, {M, k}]` is the $\chi^2$ at any point,
`DeltaChi2Plot[model, {M, 500., 50000.}, {k, 0.1, 3.}, ScalingFunctions -> {"Log", "Log"}]` draws the plane (the
EXCLUDED side is filled), and the rules may contain SM couplings at the matching scale, as on the running's
trajectory: `MaeliSMCoupling["yt", M]`. One-loop rules are written out with their $1/(16\pi^2)$; in a Matchete or
SOLD result replace `hbar -> 1/(16 Pi^2)` or `onelooporder -> 1` first. A result in the Mainz basis of
arXiv:2601.19974 is converted to Maeli's Warsaw coefficients with `MaeliChangeBasis`
(`reference.md`).

The coefficients keep their units of $\mathrm{TeV}^{-2}$; the scale is where they are defined. With
`"HiScale" -> 10000.` (a number) the running goes to that fixed scale. Running matters most for coefficients that
reach the data only through it (e.g. top-quark operators in the pole data); a bound that comes from a two-loop mixing
alone is indicative: compare with `"RGLoopOrder" -> 1` and quote the loop order. Without a model, `"HiScale"` with
`"Coefficients" -> {...}` gives a likelihood in the coefficients at the high scale (`"HiScale" -> L`, a symbol: the
scale is a variable of it).

### A fit of several coefficients

Choose the coefficients to fit; the others stay at zero. When the $\chi^2$ is quadratic in them (always with
the default `"EFTtruncation" -> "Linear"`, as long as the SM inputs are fixed or `"ParametricSM" -> "Linear"` and no
nonlinear `"Overrides"` depend on them) the fit is exact:
$\chi^2 = c_0 + b\cdot v + v\cdot F\cdot v$, best fit $-F^{-1}b/2$, covariance $F^{-1}$.

```mathematica
vars = {CHD, CHWB, CHl3[1, 1]};
q = Chi2QuadraticForm[lep, vars];
cov = Inverse[q["Matrix"]]; best = -cov . q["Linear"]/2; err = Sqrt[Diagonal[cov]];
{best, err, cov/Outer[Times, err, err]}  (* {{0.00119, -0.000295, -0.00604}, {0.0150, 0.00628, 0.00621}, {{1, -0.917, -0.128}, {-0.917, 1, -0.142}, {-0.128, -0.142, 1}}} *)
```

The three parts are the best fit, the errors and the correlation matrix. `HessianMarginalize`
gives the same fit with the intervals at $\Delta\chi^2 = 4$ (`"DeltaChi2"`), the best fit $\pm 2$ errors
(here $0.00119 \pm 0.0300$), and finds the directions the data do not constrain; `hm["BestFit"]`,
`hm["Covariance"]` and `hm["Correlation"]` give the rest, `BoundTable[hm]` a table:

```mathematica
hm = HessianMarginalize[lep, vars];
hm["Bounds"][CHD]["Marginalized"]  (* {-0.0288, 0.0312} *)
```

- **A joint fit is not a set of single-coefficient bounds.** Here the errors are up to three times the
  one-at-a-time ones (0.0045, 0.0019, 0.0047 at $\Delta\chi^2 = 1$), because the coefficients are correlated
  ($-0.92$ between `CHD` and `CHWB`). Say which of the two a number is.
- **Is the fit determined?** Look at `Eigenvalues[q["Matrix"]]`. Eigenvalues many orders of magnitude below
  the largest (state the cut you use) are directions the data do not constrain at this order: the inverse is
  then meaningless. Today's pole data depend on 178 coefficients, but only 15 eigenvalues of their Hessian are
  above $10^{-8}$ of the largest. `HessianMarginalize` decides this on the response of the data instead and
  lists the combinations in `"FlatDirections"` (with every coefficient free, `HessianMarginalize[lep]` finds
  157). Fit fewer coefficients, impose a flavor symmetry, add data, or add priors (`AddPriors`).
- **With `"EFTtruncation" -> "Quadratic"`** `Chi2QuadraticForm` stops with an ERROR when the predictions have
  quadratic terms in the listed coefficients (the $\chi^2$ is then a quartic polynomial in them).
  Minimize instead, `FindMinimum[f[x1, x2], {{x1, 0.}, {x2, 0.}}, Gradient :> grad[x1, x2]]` with
  `f = Chi2Function[lik, vars]` and `grad = Chi2Gradient[lik, vars]`, from several starting points, since
  there can be several minima; $2H^{-1}$ with `Chi2Hessian` at the minimum is then a local error, which misses
  a second allowed region. A coefficient that enters only squared (with `"Quadratic"` only: under the
  linear default it is not a variable) has zero curvature at zero on Asimov data at the SM; with measured
  data the residuals give it a curvature of either sign there. It is still bounded: use
  `SingleOperatorBounds` or a scan for it.

### Floating the SM input parameters

With `"ParametricSM" -> "Linear"` the Z/W-pole and top-threshold predictions depend on
fractional shifts of $m_Z$, $m_t$, $m_H$, $\alpha_s(m_Z)$ and $\alpha(m_Z^2)$ (`SMInputShifts`), which are
then variables of the likelihood like the coefficients. Priors on them: the ready-made sets
`SMInputPriorsPDG2025`, `SMInputPriorsFCCee`, or your own, with `AddPriors`. A bound with
the inputs floating is a profiled one: for a quadratic $\chi^2$ on projected data, the variance of the last
variable with the others profiled is $(F^{-1})_{nn}$.

```mathematica
(* FCC-ee pole data, the five inputs floating: the bound on |C_HD| at Delta chi2 = 4 *)
edge[sc_, priors_] := Module[{lik, vs, F, last},
  lik = BuildLikelihood[sc, GetObservables["Future", "ZandWpole_ee", {"Z_pole", "W_pole"}, EWPOTheory -> sc],
    "ParametricSM" -> "Linear", "EFTtruncation" -> "Linear"];
  If[priors, lik = AddPriors[lik, SMInputPriorsFCCee]];
  vs = Append[SMInputShifts, CHD]; F = Chi2QuadraticForm[lik, vs]["Matrix"];
  last = UnitVector[Length[vs], Length[vs]];
  Sqrt[4 last . LinearSolve[F, last]]];
Table[edge[sc, p], {sc, {"S0", "S1"}}, {p, {False, True}}]  (* {{0.01117, 0.001567}, {0.008649, 0.001444}} *)
```

Rows: scenarios S0, S1; columns: without and with the FCC-ee prior set.
`HessianMarginalize[lik, Append[SMInputShifts, CHD]]` gives these intervals directly, and `"Profile"`
minimizes over the inputs at every point of a function or a plane (`Chi2Function`, `Chi2Gradient`, `DeltaChi2`,
`DeltaChi2Plot`); it reaches 4 at the edge above:

```mathematica
lik = AddPriors[BuildLikelihood["S1", GetObservables["Future", "ZandWpole_ee", {"Z_pole", "W_pole"},
    EWPOTheory -> "S1"], "ParametricSM" -> "Linear"], SMInputPriorsFCCee];
Chi2Function[lik, {CHD}, {0.0015}, "Profile" -> "SMInputs"]  (* 4.318 *)
```

When only the coefficients matter, let the build integrate the inputs out: every function, `SingleOperatorBounds`
and `BoundTable` included, then has them free, and the shifts are no longer variables.

```mathematica
lik = BuildLikelihood["S1", GetObservables["Future", "ZandWpole_ee", {"Z_pole", "W_pole"}, EWPOTheory -> "S1"],
  "SMInputPriors" -> SMInputPriorsFCCee];
SingleOperatorBounds[lik, {CHD}][CHD]["EffScale"]  (* 26.32 *)
```

Build all likelihoods that depend on the inputs with the same `"SMInputPriors"` before merging them.

So there are three ways to treat the inputs, and a bound should say which one it uses:

- **fixed** at their central values (the default, no option): here 0.00031, or 57 TeV;
- **variables** of the likelihood, with `"ParametricSM" -> "Linear"` and priors from `AddPriors`: `lik["Variables"]` contains
  the shifts too, so to set "all coefficients to 1" use `Complement[lik["Variables"], SMInputShifts]`. `SingleOperatorBounds`
  holds them at zero; profile or marginalize them as above;
- **integrated out**, with `"SMInputPriors"`: here 0.00144, or 26 TeV, the same as profiling.

`Chi2Function[..., "Details" -> True]` returns the fitted shifts next to $\chi^2$ in the last two cases (in the second with
`"Profile" -> "SMInputs"`). $\alpha(m_Z^2)$ is the on-shell
coupling ($1/\alpha = 128.94$), not the $\overline{\rm MS}$ one. The bottom and charm masses are held at their
own scale, $\bar m_b(\bar m_b)$ and $\bar m_c(\bar m_c)$, so $\alpha_s$ also enters the hadronic widths and
ratios through their running to $m_Z$ (do not add this term yourself).

### A flavor symmetry

```mathematica
u3 = ImposeFlavorSymmetry[lep, "U3^5"];
{Length[u3["Variables"]], Values[#["EffScale"] & /@ SingleOperatorBounds[u3, {CHl3["pp"], CHe["pp"]}]]}  (* {35, {10.4, 8.01}} *)
```

Presets `"U3^5"`, `"U2^5"`, `"U2^2xU3^3"`, `"MFPcore"`, `"U1^14"`; `FlavorInvariants[sym]["Parameters"]` lists
the parameters and `FlavorRules` maps coefficients to them. A parameter name is the operator with a string of
index positions (`CHl3["pp"]`: the same value for all three generations). With running, give the symmetry to
`BuildLikelihood` (`"FlavorSymmetry" -> "U2^5"`), so that it holds at the high scale; never impose a symmetry
by leaving coefficients out of the running.

### Adding a contribution of your own to a prediction

`"Overrides" -> {obs -> expr}` **replaces** the whole SMEFT shift of `obs` (one expression per bin, in the
units of the observable) and is used as given: no truncation, K-factor or running is applied to it. To add to
Maeli's shift, include the stored one, the parts your truncation keeps: `BSMShift[obs]` (give it the `"PertOrder"` of the build, `"NLO"` by default; it takes `"LO"` where an observable has no NLO
shift, as the build does) returns `<|"Linear" -> ..., "Quadratic" -> ...|>`. Add `entry["Linear"]` under the
linear default, `entry["Linear"] + entry["Quadratic"]` with `"EFTtruncation" -> "Quadratic"` (the override is
not truncated, so adding the quadratic part to a linear build silently makes that observable quadratic):

```mathematica
entry = BSMShift["MW"];
extra = BuildLikelihood["LEP, extra MW shift", GetObservables["Current", "ZandWpole_ee"],
  "Overrides" -> {"MW" -> entry["Linear"] + {0.01 X}}];  (* X: a parameter of yours, so only its "Interval" has a meaning, not its "EffScale" *)
#["Interval"] & /@ Values[SingleOperatorBounds[extra, {X}]]  (* {{-1.29, 2.29}} *)
```

`SMPrediction[obs]` gives the SM value per bin with the default options, for a shift given relative to the SM.
New measurements are three plain files under `code/` (User Guide, "Adding your own data").

### Projections

The `"Future"` era holds the projections of record. For a projection of your own from a current block:
`"AsimovCentrals" -> True` with `"StatErrScale"`, `"SystErrScale"` (e.g. `Sqrt[137./3000.]` and `0.5`).
`"AsimovCentrals" -> True` also recenters a Future block when a non-default SM baseline
(`"SMPredictions" -> "OrderMatched"`) is used; without it such a build is not at $\chi^2 = 0$ at the SM point.

## Reporting a result

State every time: the data (era, classes, scenario), `"EFTtruncation"`, `"PertOrder"`, the running (scale, loop
order, which coefficients are non-zero at the high scale), the SM inputs (fixed, or floating with which priors),
the $\Delta\chi^2$ threshold and the point it is counted from, and that the other coefficients are held at
zero, not profiled (unless you profiled them). Maeli does not judge whether the EFT is valid at the scales it
reports, nor whether a bound that rests on quadratic terms alone is meaningful; say so where it matters.

**What to cite** with a result: Maeli (the paper named in `CITATION.cff`).

Before reporting, check the setup on a number you know: `GetObservables["Current", "ZandWpole_ee"]` with the
default options gives $\chi^2 = 20.12$ at the SM point (above).
