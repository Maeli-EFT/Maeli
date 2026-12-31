# Maeli user guide

Maeli builds a $\chi^2$ likelihood as a **symbolic polynomial in SMEFT Wilson
coefficients**. You choose the data, build once, and then evaluate,
minimize or scan the polynomial with ordinary Mathematica tools.

Contents: [Loading](#loading) · [How the data are organized](#how-the-data-are-organized)
· [Selecting data](#selecting-data-getobservables) · [Building a likelihood](#building-a-likelihood)
· [Theory prediction](#the-theory-prediction) · [Uncertainties](#uncertainties)
· [Pulls](#pulls-and-diagnostics) · [Combining, priors, saving](#combining-priors-saving)
· [Fast evaluation](#fast-evaluation) · [Bounds and planes](#bounds-and-planes)
· [SM inputs and priors](#sm-input-parameters-and-priors) · [RGE running](#rge-running)
· [Flavor symmetries](#flavor-symmetries) · [Adding your own data](#adding-your-own-data)

Where every number comes from: [DataSources.md](DataSources.md). How the
predictions are computed and checked, observable by observable:
[PhysicsNotes.pdf](PhysicsNotes.pdf). A guide for AI assistants, in plain
Markdown, is `skills/maeli/SKILL.md`.

## Loading

To install Maeli, evaluate this in a notebook:

```mathematica
Import["https://raw.githubusercontent.com/Maeli-EFT/Maeli/main/install.wl"]
```

It downloads the current release (about 90 MB), checks every file against the
list of fingerprints that comes with it, puts Maeli into your Wolfram
Applications folder and loads it once in a separate kernel as a test. If Maeli
is installed there already, it asks first and keeps the old copy beside the
new one as `Maeli.previous`. If there is a `Maeli.previous` from an earlier
update, Maeli's own files in it are deleted, one by one. Anything else in it (a
notebook you saved there, a file you edited, a symbolic link and what it points
to) is kept, normally in `Maeli.previous-<date>`; the installer prints where. Keep your own
notebooks outside the folder of Maeli. Nothing is changed if the download fails
or is damaged. A folder that is a git clone or a symbolic link is never
changed. At the end the installer prints how to load the new copy.

**Updates.** `MaeliCheckForUpdate[]` compares your
version with the current release, shows what is new and installs it if you
agree. In a script, which cannot ask, use
`MaeliCheckForUpdate["Install" -> True]`. Restart the kernel after an update
(until then the session runs the old version; asked again, it says the new one
is already installed).
Maeli never uses the internet when it loads. Only the current release is
offered: keep your copy if you need the numbers of an older version again.

**Options of the installer**, set before the `Import`, for a script or
another folder:

```mathematica
MaeliInstaller`$Options = {"Overwrite" -> True, "Directory" -> "/path/to/Maeli"};
```

**By hand**, download the repository (on its GitHub page, Code $\to$
Download ZIP), unzip it, rename the folder from `Maeli-main` to `Maeli` and
move it into your Wolfram Applications folder, which this opens:

```mathematica
SystemOpen[FileNameJoin[{$UserBaseDirectory, "Applications"}]]
```

**Finding help.** Start a new session after installation. Select `BuildLikelihood` in a notebook and choose Find Selected Function
in the Help menu (or right-click it and choose Get Help; the F1 key on Windows and Linux). The options are listed under *Details and Options*, and
*Examples*, *Options* shows each of them in a calculation. *Related Guides* opens the Maeli guide
and its four tutorials. If a name is shared with another package, choose
MaeliHelp. The saved results of the examples need the complete data release
and the default settings. A copy kept in another folder and loaded with its
full path registers its help when it loads. If the help of another
Maeli copy is installed in the Applications folder, the load prints a NOTE,
and Mathematica may ask which page to open. `?BuildLikelihood` prints a short
description of a function.

To load Maeli in any session, evaluate

```mathematica
Get["Maeli/Maeli.m"];
```

or ``<< Maeli` `` (the same, unless another folder
on `$Path` holds a Maeli: the installer prints the command that loads the copy
it installed).

To keep Maeli elsewhere, give `Get` the full path to `Maeli.m` instead.
`Get` loads the data under `code/` and prints the version, in a notebook under
the Maeli logo (`$MaeliBanner = "Text"` before loading leaves the logo out). It
then says where to start: one example to copy, and in a notebook a link to the
guide page of the help, in a script or a terminal a pointer to the
documentation. The example is left out when `loadEras` or `loadClasses` leave
out the current pole data. `PrintDatasetSummary[]` prints the counts of the data
by era, class and subclass and several example calls.
`$MaeliVersion` gives the version as a string.

**Scripts.** Run a script with `wolframscript` or with the kernel itself
(on macOS the kernel is not on the `PATH`, so give its path):

```bash
wolframscript -file myscript.wl
/Applications/Wolfram.app/Contents/MacOS/WolframKernel -script myscript.wl
```

An ERROR of Maeli usually aborts such a script where it occurs, and the
process still exits with code 0. Search the output for `ERROR` (and for
Wolfram messages), and print a last line of your own to check that the script
reached its end. The labels of
observables in results (see *Observable labels*) print there as their
typesetting boxes, e.g. `DisplayForm[SubscriptBox["m", "W"]]`;
`ObservableLabel[label, "Text"]` gives the plain text, `m_W`.

To load only part of the data, set these before `Get`:

```mathematica
loadEras = {"Current"};  (* default: {"Current", "Future"} *)
loadClasses = {"ZandWpole_ee", "Top_LHC"};  (* default: All *)
```

A block that measures an observable defined in a class you did not
load (possible with data of your own; no shipped block does) has that
observable loaded anyway, with a NOTE.
A name that is not an era, or not a class of the eras loaded (a class is
a folder under `code/<section>/<era>/`, so classes of your own count), is
an ERROR with a suggestion; nothing is loaded and an earlier load stays as
it was. Loading again in the same session is safe: the display names of the
earlier load are cleared first.

## How the data are organized

Everything sits in a tree **era $\to$ class $\to$ subclass $\to$ block $\to$ observable**.

- **Era:** `"Current"` (real measurements) or `"Future"` (projections). The
  measured values of a projection are set equal to the SM prediction ("Asimov
  data"), so its $\chi^2$ is 0 at the SM point.
  The LHC projections are those of the same ATLAS and CMS measurements to
  3000/fb, so one likelihood cannot hold LHC blocks of both eras (an ERROR:
  the projection contains the Run 2 events). Current and Future
  $e^+e^-$ data (LEP/SLD with FCC-ee) can be combined, and so can
  LHC data of one era with $e^+e^-$ data of the other.
- **Class and subclass:** e.g. `ZandWpole_ee` (subclasses `Z_pole`,
  `W_pole`, `angular_ratios`), `Higgs_LHC` (`signal_strength`,
  `HH`), `Top_LHC` (`tt`, `4top`, `single_top`, `ttbb`), `AbovePole_ee` (`difermion`, `eeWW`,
  `W_branching`, `tt_threshold`, `Higgs`). `PrintDatasetSummary[]` lists them
  (the Future data under the default scenario S1, so not `angular_ratios`,
  which exists in S3 only).
- **Block:** the unit a likelihood is built from — the smallest set of
  observables whose uncertainties are correlated with each other (e.g.
  the eight LEP Z-lineshape and lepton-asymmetry observables in
  `Z1-LEP`). Most blocks
  hold a single observable. A likelihood is a list of blocks. A block is used
  whole, unless you name single observables of it (see *Selecting data*).
- **Observable:** one measured quantity, possibly with several bins
  (e.g. a differential cross section).

Future Z/W-pole data are the FCC-ee projections in four variants, the
theory-uncertainty scenarios. You pick one with the option `EWPOTheory`
(below).

**LHC data** (`Top_LHC` and `Higgs_LHC`). Every subclass has today's
measurements (Current) and their HL-LHC projections (Future):

| Subclass | Data |
|----|----------------|
| `tt` | CMS $t\bar t$: $m_{t\bar t}$, and the normalized $\lvert y_{t\bar t}\rvert$ and $\cos\theta^*$ distributions (3 observables) |
| `4top` | the four-top rate, CMS and ATLAS (1 observable) |
| `single_top` | $t$ channel, $s$ channel and $tW$ from 5.02 to 13.6 TeV, normalized $t$-channel rapidity distributions, $W$ helicity fractions (12 Current and 7 Future observables) |
| `ttbb` | four CMS measurements of $t\bar t b\bar b$ in the full phase space, three of them projected (1 observable) |
| `signal_strength` | ATLAS and CMS Higgs signal strengths, production times decay (28 and 29 cells) |
| `HH` | di-Higgs, ATLAS and CMS combined (1 observable) |

- Measurements that share one SM prediction are the bins of one observable, so
  that the error of the prediction is correlated between them:
  `LHC_tttt_13TeV` has the bins `CMS` and `ATLAS`. An override of such an
  observable takes one value per bin.
- With `"EFTtruncation" -> "Quadratic"` some Higgs coefficients have a second
  allowed interval on their line. Two examples ($\Delta\chi^2 = 4$): $C_{dH}^{33}$ today has one at
  $[-0.405, -0.376]$, an artifact of truncating the ratio
  production $\times$ decay / width at second order; $C_{uH}^{22}$ at the
  HL-LHC has one at $[0.103, 0.158]$, around the point where the $c\bar c$
  amplitude is equal and opposite to the SM one, which the unexpanded ratio
  allows too. The default `"Region" -> "SM"` quotes the interval around zero.
- The error of the high bin of the HL-LHC di-Higgs block is fitted so that the
  *quadratic* prediction reproduces the published interval of $\kappa_\lambda$;
  a linear build gives a slightly different one (`docs/DataSources.md`).

**$e^+e^-$ data above the Z pole** (`AbovePole_ee`).
For `difermion`, `eeWW` and `W_branching` the SMEFT
prediction is our own tree-level calculation, linear and quadratic in the
Wilson coefficients; the threshold scan is described under *SM input
parameters and priors*. `docs/DataSources.md` gives the details of each set.

| Subclass | Current (LEP2) | Future (FCC-ee) |
|---|---|---|
| `difermion` | $e^+e^- \to q\bar q, \mu\mu, \tau\tau$ cross sections and asymmetries at 130–207 GeV, normalized $\mu$ and $\tau$ angular distributions, Bhabha scattering, and $R_b$, $R_c$, $A_{FB}^b$, $A_{FB}^c$ of the four experiments (20 observables) | $e^+e^- \to ee, \mu\mu, \tau\tau, b\bar b, s\bar s, c\bar c$ in bins of $\cos\theta$ at 163, 240, 345 and 365 GeV, and $t\bar t$ at 365 GeV (25 observables) |
| `eeWW` | the total $W$-pair rate at eight energies and the shape of the $W^-$ angular distribution at four (5 observables) | the total rate at 240, 345 and 365 GeV, and at each energy the averages of 14 optimal observables in four semileptonic samples (4 observables) |
| `W_branching` | the three leptonic $W$ branching fractions | the same, projected |
| `tt_threshold` | – | the $t\bar t$ threshold scan (*SM input parameters and priors*) |
| `Higgs` | – | $e^+e^- \to ZH$ at 240 and 365 GeV: the inclusive rate and $\sigma(ZH)\times\mathrm{Br}$ of ten Higgs decays, as ratios to the SM (1 observable, 22 bins; see below) |

- At LEP2 the SM value of each number is that of the experimental paper,
  with two exceptions in $R_b$, where we use our prediction scaled to that
  experiment's own SM values at other energies: ALEPH at 205 and 207 GeV, and
  OPAL's 2005 paper, whose values are shown only in a figure. Our calculation gives the relative change: folded with
  initial-state radiation for the cross sections, asymmetries and
  distributions, and from the tree-level partial widths (no radiation) for
  the $W$ branching fractions. At FCC-ee the projections are Asimov data at
  our own prediction (the branching fractions at the SM value 0.1083).
- The FCC-ee blocks of these three subclasses follow `EWPOTheory`: theory
  errors in S0 only (none for the branching fractions), none in S1–S3. (The
  threshold scan has a 25 MeV theory error on the mass in S0 and S1.)
- These blocks do not depend on the SM input parameters of
  `"ParametricSM"` (only the threshold scan does).

**The $e^+e^- \to ZH$ block** (subclass `Higgs`, Future only). One observable, `FCCee_ZH_Higgs`, in one block per theory scenario
(`eeZH-FCCee0` to `eeZH-FCCee3`):

```mathematica
zh = GetObservables["Future", "AbovePole_ee", "Higgs", EWPOTheory -> "S1"];
#["Name"] & /@ zh  (* {"eeZH-FCCee1"} *)
SMPrediction["FCCee_ZH_Higgs"]  (* 22 ones: the values are ratios to the SM *)
lik = BuildLikelihood["ZH", zh];
Length[lik["Variables"]]  (* 228; 51 with "PertOrder" -> "LO" *)
```

- **Bins:** 22, first 240 GeV, then 365 GeV; at each energy the inclusive
  $\sigma(ZH)$, then $\sigma(ZH)\times\mathrm{Br}(H\to X)$ for
  $X = b\bar b$, $c\bar c$, $s\bar s$, $gg$, $\tau\tau$, $\mu\mu$, $WW^{\ast}$,
  $ZZ^{\ast}$, $\gamma\gamma$, $Z\gamma$. Every value is a **ratio to the SM**:
  the SM prediction is 1 in every bin, and the data are Asimov data at 1.
- **Experimental errors:** Table 2 of the FCC input to the 2026 European
  Strategy (doi:10.17181/n2emg-43f06), $ZH$ columns. The hadronic bins
  $b\bar b$, $c\bar c$, $s\bar s$, $gg$ are correlated at each energy with
  the matrix of Fig. 11 of arXiv:2511.23149 (correlations from $+0.02$ to
  $+0.08$ at 240 GeV and from $+0.05$ to $+0.23$ at 365 GeV); every other
  pair of bins is uncorrelated, and so are the two energies.
- **Theory errors:** missing higher orders of the SM predictions of the
  Higgs partial widths and of $e^+e^- \to ZH$ (arXiv:2609.18607, Table 4),
  as one nuisance per partial width and one for production. `EWPOTheory`
  chooses the column: S0 conservative, S1 and S2 aggressive, S3 none.
- **`"PertOrder"`:** `"LO"` is tree level, to second order in the Wilson
  coefficients (51 coefficients with a linear term, the default truncation;
  53 with `"EFTtruncation" -> "Quadratic"`; the loop-induced decays $gg$,
  $\gamma\gamma$, $Z\gamma$ at their leading order, one loop). `"NLO"` (the
  default) adds the one-loop terms of production and decays, linear in the
  coefficients (228 coefficients; 229 with the quadratic terms). `docs/DataSources.md` and
  `docs/PhysicsNotes.pdf` give the details.
- **Not included:** $W$ fusion ($e^+e^- \to \nu\bar\nu H$) and
  $H \to$ invisible.
- The block does not depend on the SM input parameters of `"ParametricSM"`.
- **Limits of S0.** S0 is stored as the aggressive theory covariance of the
  observable plus five shared systematics of the block (the conservative
  minus the aggressive errors of $b\bar b$, $c\bar c$, $s\bar s$, $gg$,
  $\gamma\gamma$). So in S0 `"ThErrScale"` and a `"DataOverrides"` of
  `"ThErr"` or `"ThCorrMat"` act on the aggressive part only, and an
  isolated observable (the fifth level of `GetObservables`) and the pull
  rows leave the shared part out.
- **Many more coefficients.** With the block, the Future `AbovePole_ee`
  likelihood has 228 coefficients at NLO (60 without it; 84 at LO); with
  `"EFTtruncation" -> "Quadratic"` 247 (90 without it; 104 at LO). To leave
  the block out, name the other subclasses:
  `GetObservables["Future", "AbovePole_ee", {"difermion", "eeWW", "W_branching", "tt_threshold"}]`.
  With the quadratic terms and the block alone at NLO, in S1, S2 and S3 three
  lines have a second allowed
  interval far from zero, near the point where a coupling changes sign:
  $C_{eH}^{22}$ (the muon Yukawa coupling), $C_{eH}^{33}$ (the tau) and
  $C_{uG}^{33}$ (the $gg$ amplitude); in S0 also $C_{uH}^{22}$ (the charm
  Yukawa coupling, second interval $[0.1349, 0.1360]$). For example, in S1
  the allowed set of $C_{eH}^{33}$ is
  $[-0.00092, 0.00092] \cup [0.4626, 0.4643]$. The default
  `"Region" -> "SM"` of `SingleOperatorBounds` quotes the interval around
  zero; with `"Details" -> True` its `"Intervals"` lists both. With `"PertOrder" -> "LO"` more lines
  have a second interval (with the block alone eleven in S1, S2 and S3,
  twelve in S0).

## Selecting data: `GetObservables`

```mathematica
GetObservables[era, class, subclass, block, observable, opts]
```

- **Each level** takes a String, a list of Strings, or `All`. Names
  within a level are OR-ed, levels are AND-ed. Only the era is
  required; omitted levels mean `All`. The result is a list of blocks,
  ready for `BuildLikelihood`.
- **An empty list** at a level selects nothing (`{}` with a NOTE).
  A name given twice counts once.
- **Unknown names** stop with an ERROR and a "did you mean"
  suggestion. A real name that only exists in the other era gives `{}`
  with a NOTE saying why, and so does a subclass or observable that the
  scenario option `EWPOTheory` excludes. A **block** it excludes, named at
  the block level (`"Z1-FCCee0"` under the default S1), is an ERROR naming
  the block's scenario: a block belongs to one scenario.
- **Subclass level:** a block spanning several subclasses is returned
  whole for any of them, with a NOTE.
- **Observable level:** `All` keeps blocks intact. Naming observables
  returns each on its own, as a one-observable block. If it came from a
  block that correlates several observables, one WARNING says that those
  correlations are dropped.
- **Options (Future data only):** `EWPOTheory -> "S1"` (default), `"S0"`,
  `"S2"` or `"S3"` picks the FCC-ee Z/W-pole scenario (and the theory errors
  of the FCC-ee blocks above the pole). `Collider -> "FCCee"` is the default
  and only value. The scenarios differ in the theory errors:
  S0 conservative SM-prediction and extraction errors, S1 aggressive
  SM-prediction and conservative extraction errors (conservative
  SM-prediction errors where no extraction estimate exists), S2 both
  aggressive, S3 none (see `docs/DataSources.md`). S3 also holds the
  Z-pole angular ratios (subclass `angular_ratios`), which have no
  theory-error estimate and so exist only there; to leave them out, name
  the subclasses `{"Z_pole", "W_pole"}`.

```mathematica
GetObservables["Current"]  (* whole era *)
GetObservables["Current", "Top_LHC", {"tt", "4top"}]  (* subclasses *)
GetObservables["Current", All, All, "Z1-LEP"]  (* one block *)
GetObservables["Current", "ZandWpole_ee", All, All, "MW"]  (* one observable *)
GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S2"]
```

For a selection that is not a box in the tree, `Join` two calls:
`Join[GetObservables["Current", "ZandWpole_ee"], GetObservables["Future", "Top_LHC"]]`.

`PrintObservables` takes the same arguments and prints the selection
instead of returning it. Given a likelihood, `PrintObservables[lik]` prints
its observables as a tree of class, subclass and block.

`"Experiment" -> name` keeps the blocks of one
experiment, for an observable measured by several: `GetObservables["Current",
All, All, All, "AeLR", "Experiment" -> "SLD"]` (`AeLR` and `AtauLR`: LEP
and SLD).

## Building a likelihood

```mathematica
lik = BuildLikelihood[name, blocks, opts]
```

It returns a `LikelihoodObject`. For example, with the LEP/SLD pole data and
the CMS $t\bar t$ data:

```mathematica
lik = BuildLikelihood["LEP and tt", Join[GetObservables["Current", "ZandWpole_ee"],
  GetObservables["Current", "Top_LHC", "tt"]]];
lik["Chi2"]  (* the chi2, an expression in the Wilson coefficients *)
lik["Variables"]  (* the Wilson coefficients it depends on *)
lik["PullTable"]  (* one symbolic chi2 per observable, see Pulls *)
lik["Observables"]  (* class -> subclass -> block -> observables *)
lik["Options"]  (* every option used, e.g. lik["Options", "PertOrder"] *)
lik["Observables", "Top_LHC", "tt"]  (* the blocks of one subclass *)

lik["Chi2"] /. Thread[lik["Variables"] -> 0]  (* chi2 at the SM *)
lik["Chi2"] /. {CHD -> 0.1, CHWB -> -0.05} /. Thread[lik["Variables"] -> 0]
```

`Keys[lik]` lists `"Name"`, `"Chi2"`, `"PullTable"`, `"Variables"`,
`"Observables"` and `"Options"`, in this order; a likelihood built with
`"Model"` also lists `"Model"` and `"HiScale"`, and one built with a symbolic
`"HiScale"` also `"HiScale"`. Read fields by name. The likelihood also stores `"Arrays"` (the $\chi^2$ as numbers, see
*Fast evaluation*), `"PullArrays"` (the pull rows as numbers) and `"Dataset"`
(the blocks it was built from), which the functions read; `Keys` does not
list them, but `lik["Arrays"]` and the others still return them, and
`Normal[lik]` shows every stored field (`"Observables"` is not stored: it is
made from the blocks when asked for). `lik["Observables"]` gives the tree with the
block level always there, so that every level is an association; when a
likelihood has blocks of both eras the tree starts with the era.


`lik["Chi2"]` is written as a sum of squares of polynomials, which keeps it
small; `Expand` turns it into one polynomial. For a very large likelihood
(more than one million terms) it is not written at all unless you ask for
it: see *Fast evaluation*.

Options (defaults in bold; `Options[BuildLikelihood]` lists them all):

| Option | Values | Effect |
|----|---|-----|
| `"EFTtruncation"` | **`"Linear"`**, `"Quadratic"` | Keep only the terms linear in the Wilson coefficients, or add the quadratic ones. |
| `"PertOrder"` | **`"NLO"`**, `"LO"` | Order of the SMEFT prediction; falls back to LO where no NLO exists. |
| `"SMPredictions"` | **`"Best"`**, `"OrderMatched"` | SM prediction at the SM point: the preferred one, or the one stored at the same order as `PertOrder`. |
| `"BSMKFactorLift"` | **`False`**, `True` | Rescale the SMEFT shift by the SM K-factor (see below). |
| `"AsimovCentrals"` | **`False`**, `True`, `"Best"`, `"OrderMatched"` | Replace the measured values by the SM prediction (projection studies). |
| `"StatErrScale"`, `"SystErrScale"`, `"ExpErrScale"`, `"ThErrScale"` | **`1.`** | Multiply the corresponding uncertainties of each observable; shared systematics of a block (`"SharedSys"`: the theory error of the LEP2 leptonic asymmetries, the S0 part of the FCC-ee $ZH$ theory errors) are not scaled. |
| `"DataOverrides"` | **`{}`** | Replace data for one build (see below). |
| `"Overrides"` | **`{}`** | Replace an observable's SMEFT shift for one build. |
| `"HiScale"`, `"RGLoopOrder"`, `"Coefficients"` | **`None`**, **`2`**, **`All`** | RGE running to a high scale (see below). |
| `"FlavorSymmetry"` | **`None`**, a preset or a list of factors | Build in the invariant parameters of a flavor symmetry (see *Flavor symmetries*). |
| `"Model"` | **`None`**, a list of rules | Make the likelihood a function of the parameters of a model (see *Models*). |
| `"RGEFunc"`, `"BypassRGE"` | **`None`**, **`False`** | A running function of your own; switch the running off (see below). |
| `"BuildPullTable"` | **`True`**, `False` | `False` skips the pull rows. |
| `"Pulls"` | **`"blocks"`**, `"bins"` | One pull row per observable or per bin. |
| `"Parallel"` | **`False`** | Run the calls of a running function of your own (`"RGEFunc"`) on parallel kernels. |
| `"ParallelInit"` | **`Hold[Null]`** | Held code run on each parallel kernel first (e.g. ``Hold[Needs["DsixTools`"]]``). |
| `"Verbose"` | **`True`** | Print build progress. |
| `"ParametricSM"` | **`False`**, `True`, `"Linear"`, `"Quadratic"`, `"Exact"` | Let the SM input parameters vary (see *SM input parameters and priors*). |
| `"SMInputPriors"` | **`None`**, a prior set | Integrate the SM input parameters out with these priors (see *Integrating the inputs out*). |
| `"SymbolicChi2"` | **`Automatic`**, `True`, `False` | Write the symbolic `lik["Chi2"]` and `lik["PullTable"]`: by default only below one million terms (see *Fast evaluation*). |

A misspelled option name stops with an ERROR and suggests the closest
valid one, here and in the other functions. (The functions of the running and
the change of basis, such as `MaeliEvolve` and `MaeliChangeBasis`, give a
Mathematica message and return `$Failed` instead.) A value that an option
does not allow (`"EFTtruncation" -> "linear"`, `"BuildPullTable" -> "True"`
as a string, an error scale that is not a positive number, an
`"Overrides"` rule for an observable that does not exist) is an ERROR
too, not a fallback to the default. Every block covariance
must be symmetric and positive definite, else the build stops naming
the block.

## The theory prediction

For each bin,

$$T = \mathrm{SM} + \mathrm{shift}(c), \qquad \mathrm{shift}(c) = \sum_i L_i c_i + \sum_{ij} Q_{ij} c_i c_j$$

- **Wilson coefficients** are dimensionless, with $\Lambda = 1$ TeV: `CHD -> 1`
  means $C_{HD}/\Lambda^2 = 1/\mathrm{TeV}^2$. They are named as in DsixTools (`CHD`,
  `CHl3[1,1]`, `Cqq1[3,3,3,3]`, ...), in its symmetric convention: values
  from wilson, flavio or smelli (the WCxf convention) differ for some
  four-fermion operators and are converted with `FromWCxf` (see *Values
  in the WCxf convention* below).
- **`EFTtruncation -> "Linear"`** (the default)
  keeps only the $L$ terms, the strict order $1/\Lambda^2$;
  **`"Quadratic"`** adds the $Q$ terms, an
  incomplete order $1/\Lambda^4$. Say which one a result uses.
  With `"Linear"` the $\chi^2$ is a quadratic polynomial in the
  coefficients (unless an override or a model makes it otherwise), so each
  coefficient has one allowed interval, and a coefficient that enters only
  squared, without interference with the SM, is not a variable: `Higgs_LHC`
  has 54 coefficients, and 70 with `"Quadratic"`.
  The Z/W-pole predictions have $Q$ terms too: the tree-level squares, the same at LO
  and NLO, for the real parts of flavor-diagonal coefficients. Each decay
  amplitude is linear in the coefficients and is squared; ratios and
  products of rates ($R_\ell$, $R_q$, $\sigma^0_{\rm had}$, the asymmetries)
  are expanded to second order; $M_W$ has none. With `"Quadratic"` the pole
  data then also bound coefficients that enter only squared (the dipoles
  of $e$, $u$, $d$ and $C_{Hud}[1,1]$, $C_{Hud}[2,2]$: 0.3 to 1.9 TeV
  from LEP, 0.9 to 4.1 TeV from FCC-ee in scenario S1); the other bounds
  move by up to 8% on LEP data and by up to 0.08% (S1) or 0.21% (S0) at
  FCC-ee. `Chi2QuadraticForm` on pole data then needs `"Linear"` when the
  listed coefficients have quadratic pole terms.
- **`PertOrder`** selects the LO or NLO SMEFT prediction where both
  exist; the Z/W-pole shifts exist at both orders.
- **`SMPredictions`**: each observable stores its SM prediction under
  `"best"` and under `"LO"`, and where available `"NLO"`. `"Best"` uses
  the preferred one; `"OrderMatched"` uses the value stored
  for the order given by `PertOrder`, or the `"LO"` value where there is none
  (a dataset may store the same value for several orders).
- **`BSMKFactorLift -> True`** multiplies the shift by
  $K = \mathrm{SM}(\mathrm{baseline})/\mathrm{SM}(\texttt{PertOrder})$, bin by bin, where the baseline is the SM
  chosen by `SMPredictions` ($K = 1$ where the denominator vanishes). With
  `"Best"` this lifts the shift to the preferred SM, e.g. the four-top
  shift, computed at the LO SM of 6.593 fb, is scaled by $13.4/6.593$; with
  `"OrderMatched"` $K = 1$ and the option changes nothing.
  A normalized distribution is lifted as a distribution: the two normalized CMS
  $t\bar t$ shapes store a second shift table, `"Lifted"`, made from the
  absolute bins, each times its own $K$, and then normalized, and use it
  under the lift with `"Best"`; it still integrates to zero over the
  ten bins (with the bin widths). With the lift off (the default) the
  leading-order shift is normalized with the NNLO shape, which matters
  for a shape alone and a coefficient that changes mainly the rate:
  `CuG[3,3]` from the $|y_{t\bar t}|$ shape alone is bounded at 0.174 TeV
  by default and at 0.090 TeV with the lifted table (linear; 0.356 and
  0.412 TeV with the quadratic terms). In the whole $t\bar t$ block, with
  $m_{t\bar t}$ not lifted, the lifted shape tables move that bound by
  less than 1%. Switching the lift on also lifts $m_{t\bar t}$ and moves
  the bounds of the block much more: `CuG[3,3]` today from 1.38 to
  1.75 TeV (linear), at the HL-LHC from 1.73 to 2.13 TeV.
  The lift assumes that the QCD corrections of the SMEFT part equal those of
  the SM, which in general they do not (see App. C.1 of arXiv:2608.10064):
  compare the bounds with and without it.
- **$t\bar t b\bar b$:** the SMEFT part of this block always contains the SM
  $K$-factor, about 4, whatever this option says. The leading-order rate moves by
  56% when the scale changes from $2m_t$ to $m_t$, the ratios of the SMEFT terms to
  the SM only by 3 to 30%, so Maeli stores the ratios times the SM prediction of
  each measurement.
- **`"Overrides" -> {"GamZ" -> expr}`** replaces that observable's shift
  by `expr` exactly as given (one expression per bin; no truncation, no
  K-factor, no RGE). For a shift `rel` given relative to the SM, use
  `"GamZ" -> SMPrediction["GamZ"] rel`: `SMPrediction[obs]` returns the SM
  central value a build uses, one entry per bin. Give it the same
  `"SMPredictions"` and `"PertOrder"` options as the build. The likelihood
  keeps each override as it was when built (a delayed rule `:>` is
  evaluated then, e.g. inside a loop), so a saved likelihood, its pull
  rows and a merge use the same shift; of two rules for one observable the
  first counts.
- **`BSMShift[obs]`** returns the stored shift,
  `<|"Linear" -> {...}, "Quadratic" -> {...}|>` with one polynomial per bin
  (option `"PertOrder"`), without running or K-factor. To add a term of your
  own to it, `"Overrides" -> {"MW" -> BSMShift["MW"]["Linear"] + {extra}}` for
  a linear build (add the `"Quadratic"` part too for a quadratic one).

### Values in the WCxf convention

Maeli works in DsixTools' **symmetric** basis:
the Lagrangian sums over every flavor index, and the components that an
index symmetry of the operator relates are kept and are equal. For two
identical lepton currents, $C_{ll}^{2112} = C_{ll}^{1221}$, so
$\mathcal L \supset C_{ll}^{1221} Q_{ll}^{1221} + C_{ll}^{2112} Q_{ll}^{2112} = 2\thinspace  C_{ll}^{1221} Q_{ll}^{1221}$.
One component of each set is the name in Maeli, `Cll[1, 2, 2, 1]`; the
other, `Cll[2, 1, 1, 2]`, is not a name. The **WCxf** convention (used by
wilson, flavio and smelli, arXiv:1712.05298) keeps only that one component
and sums over such components only, so it writes the same term as
$C_{ll,\rm WCxf}^{1221} Q_{ll}^{1221}$: the WCxf value is twice Maeli's.
In general $C_{\rm WCxf} = m\thinspace  C_{\rm Maeli}$, with $m$ the number of
components that are equal by the operator's symmetries. The component
kept is the same in both conventions (all 1356), so the names agree and
only the values differ: `Cll[1, 2, 2, 1]` is WCxf's `ll_1221`.

| Operator | $m$ |
|---|---|
| `Cll`, `Cqq1`, `Cqq3`, `Cuu`, `Cdd` | 2 when the two currents differ, $(p,r) \ne (s,t)$ (`Cll[1, 1, 2, 2]`, `Cll[1, 2, 2, 1]`); 1 otherwise (`Cll[1, 1, 1, 1]`, `Cll[1, 2, 1, 2]`) |
| `Cee` | also the Fierz identity of right-handed electrons, $C_{ee}^{prst} = C_{ee}^{ptsr}$: 4 for `Cee[1, 1, 2, 2]`, 2 for `Cee[1, 1, 1, 2]`, 1 for `Cee[1, 1, 1, 1]` |
| every other operator | 1 |

A value moved from one convention to the other without $m$ is wrong by
that factor, and nothing warns. Two functions convert values, with Maeli's
names on both sides:

```mathematica
FromWCxf[{Cll[1, 2, 2, 1] -> 0.02, Cee[1, 1, 2, 2] -> 0.04, CHl3[1, 1] -> 0.01}]
(* {Cll[1, 2, 2, 1] -> 0.01, Cee[1, 1, 2, 2] -> 0.01, CHl3[1, 1] -> 0.01} *)
ToWCxf[{Cll[1, 2, 2, 1] -> 0.01, Cqq1[1, 1, 3, 3] -> x}]
(* {Cll[1, 2, 2, 1] -> 0.02, Cqq1[1, 1, 3, 3] -> 2 x} *)
```

`FromWCxf` divides each value by $m$, `ToWCxf` multiplies it; nothing else
is done to the value, which may be a number, a complex number or an
expression. The input is a list of rules, one rule or an Association, and
the result has the same form. A name that is not a Wilson coefficient
(`SMP["dmt"]`, a symbol of yours) is passed on unchanged. A name that is
not one of the 1356 components (`Cll[2, 1, 1, 2]`: "did you mean
Cll[1, 2, 2, 1]?"), a flavor parameter (`CHq1["ii"]`), a name given twice,
or a WCxf name as a string (`"ll_1221"`) is an ERROR.

The units are not converted: WCxf values are usually in $\mathrm{GeV}^{-2}$, Maeli's
in $\mathrm{TeV}^{-2}$. A value `ll_1221 = 2e-8` from wilson is first written as
`Cll[1, 2, 2, 1] -> 0.02` (times $10^6$), and `FromWCxf` then gives 0.01.

A point from wilson or flavio, written with Maeli's names and units, is
converted before it is used:

```mathematica
lik = BuildLikelihood["pole", GetObservables["Current", "ZandWpole_ee"]];
point = FromWCxf[{CHl3[1, 1] -> 0.004, Cll[1, 2, 2, 1] -> 0.006}];
Chi2Function[lik, First /@ point, Last /@ point]
```

A model matched in the WCxf convention goes into `"Model"` the same way.
A heavy vector of mass $M$ coupled to the doublets of the electron and the
muon with couplings $g_1$, $g_2$ gives, in WCxf values,
$C_{ll}^{1111} = -g_1^2/(2M^2)$, $C_{ll}^{1122} = -g_1 g_2/M^2$,
$C_{ll}^{2222} = -g_2^2/(2M^2)$:

```mathematica
wcxf = {Cll[1, 1, 1, 1] -> -Power[g1, 2]/2 Power[1000/M, 2],
  Cll[1, 1, 2, 2] -> -g1 g2 Power[1000/M, 2],
  Cll[2, 2, 2, 2] -> -Power[g2, 2]/2 Power[1000/M, 2]};
FromWCxf[wcxf]  (* the Cll[1, 1, 2, 2] rule halved, the other two unchanged *)
vector = BuildLikelihood["heavy vector",
  GetObservables["Current", {"ZandWpole_ee", "AbovePole_ee"}],
  "Model" -> FromWCxf[wcxf], "HiScale" -> M];
SingleOperatorBounds[vector, {M}, "Fixed" -> {g1 -> 1, g2 -> 1}]
(* M above 2606 GeV *)
```

Without `FromWCxf` the coefficient $C_{ll}^{1122}$ would be twice too
large. To read a prediction written in the WCxf convention (its
coefficient of each Wilson coefficient) into Maeli, multiply the
coefficient by $m$: the prediction $a\thinspace C$ is the same in both conventions.
The covariant derivative has the same sign in both
($D_\mu = \partial_\mu + i g A_\mu$).

## Uncertainties

Each block contributes $(\mathrm{data} - T)^{\mathsf{T}} \Sigma^{-1} (\mathrm{data} - T)$, with $\Sigma$ the sum of
the experimental and theory covariances.

**Experimental errors** are stored in one of two forms per observable:

- **Combined:** a total error `ExpErr` per bin and a correlation matrix
  `CorrMat`: $\Sigma = \mathrm{diag}(\texttt{ExpErr}) \cdot \texttt{CorrMat} \cdot \mathrm{diag}(\texttt{ExpErr})$.
- **Split:** `StatErr` and `SystErr` per bin with `StatCorrMat` and
  `SystCorrMat`: $\Sigma = \mathrm{diag}(\texttt{StatErr}) \cdot \texttt{StatCorrMat} \cdot \mathrm{diag}(\texttt{StatErr}) +
  \mathrm{diag}(\texttt{SystErr}) \cdot \texttt{SystCorrMat} \cdot \mathrm{diag}(\texttt{SystErr})$.

If both forms are present, the combined one wins, separately for the
error vector and for the correlation matrix. If split errors come with a
`CorrMat` only, the total $\sqrt{\mathrm{stat}^2 + \mathrm{syst}^2}$ is used with that `CorrMat`.
Missing experimental correlation matrices default to the identity; an
observable with no experimental error at all stops the load with an
ERROR.

**Theory errors:** `ThErr` per bin with `ThCorrMat`. `ThCorrMat` has
no default: an observable without it stops the build with an ERROR.

**Correlations between observables** in a block come from the block's
`"CorrMat"`, or from named shared systematics (`"SharedSys"`, e.g. a
common luminosity uncertainty), added to $\Sigma$.

**For one build only**, `"DataOverrides"` replaces data fields without
touching the files:

```mathematica
BuildLikelihood["LEP, MW changed", GetObservables["Current", "ZandWpole_ee"],
  "DataOverrides" -> {{"MW", "Measurements", "LEP", "Central"} -> {80.36}}]
```

Allowed paths: `{obs, "Measurements", expt, key}` with key `"Central"`,
`"ExpErr"`, `"StatErr"`, `"SystErr"` or `"ThErr"`; and `{obs, key}` with
key `"CorrMat"`, `"StatCorrMat"`, `"SystCorrMat"`, `"ThCorrMat"` or
`"Scale"`. An override that does not fit the observable's error form is
an ERROR naming the right key, and so is any other rule that cannot be
applied (an unknown observable or experiment, another path, a value of
the wrong length). A correlation matrix must have a unit diagonal and
entries between $-1$ and 1 (a covariance in its place is an ERROR, also in
a file of your own). A matrix the observable does not store is used as if
it did (in place of the identity). An override that would not act is an
ERROR: a `"StatCorrMat"` or `"SystCorrMat"` when every measurement has
`"ExpErr"`, or together with a `"CorrMat"` of the same observable. When a
block has its own `"CorrMat"`, that matrix sets the experimental
correlations in the $\chi^2$ and the observable's own matrices set its pull
row, so the two must agree: an override (or an edited file) that changes an
observable's experimental correlations there is an ERROR. To change them,
edit your own copy of the files: a correlation between two observables of
the block lives in the block's matrix only, one between bins of the same
observable in both the block's matrix and the observable's own. Isolating
the observable also works but drops its correlations with the rest of the
block. `"ThCorrMat"`
belongs to the observable and always acts.

**Projections of your own:** `"AsimovCentrals" -> True` sets the data
to the SM prediction ($\chi^2 = 0$ at the SM, unless a prior has a mean that is not zero); combine it with the error
scales, e.g. `"StatErrScale" -> Sqrt[137./3000.], "SystErrScale" -> 0.5`.

## Pulls and diagnostics

`lik["PullTable"]` holds one row per observable, `{name, experiment,
chi2(c), chi2(0)}`, using that observable's own covariance (correlations
with other observables are not included, so the rows do not add up to
the block $\chi^2$ when such correlations exist). `"Pulls" -> "bins"` gives
one row per bin, using only the diagonal of the covariance. The same rows
are stored as numbers in `lik["PullArrays"]`, which the two functions below
evaluate; they work also when the symbolic table was not written.

```mathematica
EvalPullTable[lik, {CHD -> 0.1}]  (* rows, largest rise of chi2 first *)
ConstrainingObs[lik, {CHD -> 0.1}]  (* {label, experiment} from the top row *)
BuildPullTable[lik]  (* build the table later, if skipped *)
BuildPullTable[lik, "Pulls" -> "bins"] (* switch granularity *)
```

`EvalPullTable[lik, point, "Reference" -> ref]` returns one association
per row (the default reference is the SM point), with the keys

- `"Observable"`: its label;
- `"Bin"`: for an observable of several bins the bin ranked first inside it; with
  `"Pulls" -> "bins"` the bin of the row. The key is present only when the label
  names a bin (see `"Bins"` under *Observable labels*), so read rows by key: a
  position reads another field when it is absent;
- `"Experiment"`;
- `"Chi2"` and `"Chi2Ref"`: $\chi^2$ at the point and at the reference;
- `"DeltaChi2"` $= \chi^2(\mathrm{point}) - \chi^2(\mathrm{ref})$;
- `"DeltaPull"` $= \sqrt{\chi^2(\mathrm{point})} - \sqrt{\chi^2(\mathrm{ref})}$;
- `"Shift"`: how far the prediction moves, in units of the error, whatever the
  data. It is the square root of the $\Delta\chi^2$ on Asimov data centered on the
  reference prediction;
- `"Name"`: the name of the observable in the data, for a data row the key to use
  in `"Overrides"`. The row of a prior has `"Experiment"` `"prior"` and a name such
  as `"CHD_prior"`, which is not an observable.

`"RankBy"` orders the rows, largest first:
`"DeltaChi2"` (default), `"DeltaPull"` or `"Shift"`. Under the first two a row
that moves toward its measurement is negative and comes after every row that
moves away from it (it comes first only when every row improves). The same option
of `ConstrainingObs`, `SingleOperatorBounds` and `BoundTable` decides which
observable they name (`ConstrainingObs` returns `{label, experiment}` from the
first row of `EvalPullTable` under it; its label names a channel, and a
kinematic range only with `"Bins" -> All`). When every residual vanishes at the reference point, the three rank alike.
This is the case for projections centered on the SM with the reference at the SM point (the default), but not
with priors whose mean is not zero, in `AddPriors` or `"SMInputPriors"`. On real data
`"DeltaChi2"` names what moves an edge, tensions included, and `"Shift"` the
most sensitive measurement. The numbers are not rounded: `"Digits" -> 3`
rounds them to three significant figures, for a printout.

A name in the point (or the reference) must be a variable of the likelihood,
a Wilson coefficient or an SM-input shift: one point can serve likelihoods
that depend on different coefficients, but a misspelled name (`CHDD`) is an
ERROR with a suggestion, and so are a component that is not independent in
the symmetric basis (`Cll[2, 1, 1, 2]` for `Cll[1, 2, 2, 1]`) and a
variable's name in another context (`CHD` typed after loading DsixTools, on a
likelihood saved without it). `"AllowAbsent" -> True` accepts any name (symbols
of your own that another likelihood has).

**Observable labels.** `EvalPullTable`, `ConstrainingObs`, `SingleOperatorBounds` and `BoundTable` name
an observable by its label: the
quantity, then the collider or experiment and the energy, typeset in a
notebook, e.g. $\mu_{\rm ggF}^{\gamma\gamma}$ (ATLAS), $\mu_{ZH}^{bb}$
(FCC-ee 240), $(1/\sigma_{\rm had})\thinspace d\sigma_{\mu\mu}/d\cos\theta$ (FCC-ee 240),
$d\sigma/dm_{t\bar t}$ (CMS 13). For an observable of several bins, the option
`"Bins"` decides what is shown: `Automatic` (default) names the bin when the
bins are separate measurements (the production and decay cells of the Higgs
signal strengths, the channels of FCC-ee $ZH$, the single-top measurements,
an energy of a LEP2 scan) and not when they are ranges of an angle, a mass or
a rapidity, for a row of a whole observable; `All` adds the range of such a bin
($\cos\theta \in [0.54, 0.63]$); `None` names the observable only. A pull row of
one bin (`"Pulls" -> "bins"`) shows its range already under `Automatic`. The bin is
the one ranked first (`"RankBy"`) inside the observable ranked first.
`ObservableLabel` gives a label as an expression, as plain text or as TeX:

```mathematica
ObservableLabel["FCCee_ZH_Higgs", 13, "Text"]  (* the 13th bin, as plain text *)
ObservableLabel["GamZ", "TeX"]  (* "${\Gamma }_{\mathrm{Z}}$" *)
ObservableLabel[First[ConstrainingObs[lik, {CHD -> 0.1}]], "TeX"]
```

The last line takes a label that one of these functions returned (also a
cell of `BoundTable`). Outside a notebook `BoundTable` shows the plain text,
while a label in another result prints as its typesetting boxes (see *Scripts*
under *Loading*): `ObservableLabel[label, "Text"]` converts it. An
observable of your own takes its display name and its `"BinLabels"`, if any, as
labels.

## Combining, priors, saving

```mathematica
lik1 = BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]];
lik2 = BuildLikelihood["top", GetObservables["Current", "Top_LHC"]];
likJoint = MergeLikelihoods[{lik1, lik2}, "Name" -> "joint"];
```

The $\chi^2$ values are added. A block present in two inputs is an ERROR
(it would be counted twice), and so is one measurement in two inputs under
different block names (a block and an observable isolated from it; also in
`BuildLikelihood`), one observable under two future scenarios, LHC blocks of
both eras (a Run 2 measurement and its HL-LHC projection; also in
`BuildLikelihood`), different
flavor symmetries, models or high-scale coefficients (so a likelihood run by
Maeli and one that is not cannot be summed: build both with the same
`"HiScale"` and `"Coefficients"`; overrides are never run). A different
`"EFTtruncation"`, `"PertOrder"`, `"SMPredictions"`, `"ParametricSM"`,
`"Overrides"` or `"DataOverrides"`, a different running function of your own,
a different `"HiScale"` with a running function of your own (with Maeli's own
running it is an ERROR; with `"BypassRGE" -> True` nothing is run and the scales
are not compared), or a prior on one symbol in two inputs gives a WARNING;
other options, such as the error scales, are not compared. Inputs built with
`"SMInputPriors"` have a rule of their own (see *Integrating the inputs out*). A plane with `"Combine" -> True` (below)
makes the same checks.

```mathematica
likP = AddPriors[lik1, {CHD -> 0.5, CHWB -> {0.1, 0.2}}];
```

adds Gaussian priors, $((c - \mu)/\sigma)^2$, centered at $\mu = 0$ (`c -> sigma`)
or at $\mu$ (`c -> {mu, sigma}`), each with its own pull row. The rules may be
a list or an association. An invalid rule stops with an ERROR: a wrong form,
$\sigma \le 0$, or a name that is not a variable of the
likelihood, an independent Wilson coefficient, a flavor parameter or an SM
input shift, such as a typo (`CHDD`) or `Cll[2, 1, 1, 2]` for
`Cll[1, 2, 2, 1]`. `"AllowAbsent" -> True` skips only this name check:
the name becomes a new variable that only the prior constrains. A Wilson
coefficient, flavor parameter or SM input shift that the likelihood does not
have is accepted with a NOTE (its prior acts after a merge with a likelihood
that has it). The rules of the build still apply, with or without
`"AllowAbsent"`: no prior on a coefficient that `"Coefficients"` or a flavor
symmetry sets to zero or ties to others, and on a likelihood built with
`"Model"` no prior on a Wilson coefficient, nor a prior on a combination that
contains a parameter of the model (priors go on its parameters and the SM
input shifts, and with `"AllowAbsent" -> True` on a new symbol). Each rule is an independent Gaussian penalty, and there is no argument
for a covariance matrix; a prior on a linear combination of variables (below)
correlates the variables it contains.

```mathematica
file = FileNameJoin[{$TemporaryDirectory, "lik.wxf"}];
ExportLikelihood[lik1, file];  (* "Compress" -> True for smaller files *)
likIn = ImportLikelihood[file];
```

`.wxf` is binary and fast; `.m` is human-readable. A path that cannot be
written (also a folder that does not exist) and a write that stops short (a
full disk) are an ERROR, and a file already there is left as it was. A saved
likelihood keeps its $\chi^2$ and the pull rows saved with it
(`BuildPullTable[lik]` returns it unchanged when it has them). Pull rows that
`BuildPullTable` makes later (for a file saved without them, or when it is
called with an option such as `"Pulls"`) come from the data installed now. If
an update of Maeli has changed the data since the file was saved, they need not
match the stored $\chi^2$: build such a likelihood again.

Maeli is loaded into ``Global` ``, so a symbol that names a coefficient or a
variable of a likelihood must not have a value in the session (`CHD = 0.1`, a
model parameter `y = 0.75` or `y = z` left over in a notebook, a definition
`CHl3[i_, j_] := ...`): loading Maeli, building, merging, adding priors,
imposing a symmetry, the accessors, `ExportLikelihood` and `ImportLikelihood`
stop with an ERROR that names it. `Clear` it and repeat the call (a definition
made before loading Maeli: load it again in a fresh kernel). Two uses Maeli
cannot see: your own `lik["Chi2"] /. ...` evaluates such a symbol, and a symbol
with a value in a rule of `"Model"` is replaced there by that value before Maeli
reads the rule (a number, or another parameter or expression: with `yy = zz`,
`CHD -> yy` becomes `CHD -> zz`).

## Fast evaluation

`BuildLikelihood` stores the likelihood as numbers, in `lik["Arrays"]`, and
writes the symbolic `lik["Chi2"]` from them. Substituting a point into a
symbolic expression takes up to seconds for the largest likelihoods; five
functions evaluate the arrays directly instead. They give the same $\chi^2$,
up to rounding. In all five, every variable you do not list is 0 (or its
`"Fixed"` value; `Chi2Function` and `Chi2Gradient` minimize over the variables
that `"Profile"` names), and priors added with `AddPriors` are included.

**Very large likelihoods.** With quadratic terms
(`"EFTtruncation" -> "Quadratic"`) the symbolic $\chi^2$ grows like the
fourth power of the number of coefficients; with the linear default and
no running no selection of the shipped data comes near the limit below. `BuildLikelihood`
estimates its number of terms first and, above one million
(`$SymbolicChi2MaxTerms`), does not write it: it prints a NOTE, and
`lik["Chi2"]` and `lik["PullTable"]` are `Missing["NotBuilt"]`. The
functions below and `EvalPullTable` still work. `"SymbolicChi2" -> True` writes
the expression whatever its size, `False` never writes it. (Smaller limits hold
for a symbolic high scale and for `"Model"`, see *RGE running* and *Models*.) Without the
expression, `lik["Chi2"]` prints a NOTE that names the functions to use.

**The $\chi^2$, its gradient and its Hessian at a point:** give the variables
and their values, in the same order.

```mathematica
lik = BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]];
vars = {CHD, CHWB};

Chi2Function[lik, vars, {0.01, -0.02}]  (* the chi2 there, other coefficients 0 *)
Chi2Gradient[lik, vars, {0.01, -0.02}]  (* its two first derivatives *)
Chi2Hessian[lik, vars, {0.01, -0.02}]  (* the matrix of second derivatives *)
Chi2Function[lik, {CHD}, {0.01}, "Fixed" -> {CHWB -> -0.02}]  (* CHWB held fixed *)
```

The wrong number of values is an ERROR. With a symbol among the values the
result stays unevaluated until it is a number, so `Plot` and `FindMinimum` can
use it: `Plot[Chi2Function[lik, {CHD}, {x}], {x, -0.02, 0.02}]`. The exception
is `Chi2Hessian` on a $\chi^2$ quadratic in the variables: it returns the
constant matrix at once, whatever the values.

`Chi2Hessian` needs no point when the $\chi^2$ is quadratic in the variables, as
it is with the linear default of `"EFTtruncation"`: the Hessian $H$ is then the
same everywhere, and `Chi2Hessian[lik, vars]` is that matrix. One step from the
SM point gives the best fit, and $2H^{-1}$ is the covariance of the listed
variables with the others held at 0, not profiled:

```mathematica
h = Chi2Hessian[lik, vars];  (* a matrix *)
-Inverse[h] . Chi2Gradient[lik, vars, {0, 0}]  (* the best fit in the plane *)
Sqrt[Diagonal[2 Inverse[h]]]  (* one-sigma errors, other coefficients at 0 *)
```

**Without a point you get a fast function,** for many evaluations: always from
`Chi2Function` and `Chi2Gradient`, and from `Chi2Hessian` when the matrix
depends on the point (quadratic terms, or a model that is not linear in its
parameters).

```mathematica
f = Chi2Function[lik, {CHD, CHWB}];  (* a function of two numbers *)
f[0.01, -0.02]  (* as above *)
f[{0.01, -0.02}]  (* the same *)
```

A call takes well under a millisecond (0.4 ms with 678 variables); with the
point as the third argument the function is made again each time, which takes a
few milliseconds. A script that must work for both truncations is simplest
with `Chi2Hessian[lik, vars, point]`, a matrix in every case.

`f` is an expression that carries its data (shown as
`MaeliFunction[Chi2Function, <2 variables>]`, also by `Print` in a script;
`InputForm[f]` is the whole data) and is freed with the last reference to
it, so making many of them in a scan costs no memory.

**The $\chi^2$ as a formula in a few variables,** or in the parameters of a
model: `Chi2Slice` sets every other variable to 0, and with rules
`variable -> expression` it gives the $\chi^2$ of a model.

```mathematica
Chi2Slice[lik, {CHD, CHWB}]  (* a polynomial in CHD and CHWB *)

(* a model that gives CHD = -x and CHWB = 0.1 x, with x in 1/TeV squared *)
model = Chi2Slice[lik, {CHD -> -x, CHWB -> 0.1 x}];
NSolve[model - Chi2Slice[lik, {}] == 4, x, Reals]  (* Delta chi2 = 4 from the SM *)
```

**A quadratic $\chi^2$ as matrices:** `Chi2QuadraticForm` returns $c_0$, $b$ and
$F$ with $\chi^2 = c_0 + b \cdot v + v \cdot F \cdot v$, or stops with an ERROR
if the $\chi^2$ is not quadratic in the variables. It takes milliseconds;
`CoefficientArrays` of `lik["Chi2"]` can take more than ten seconds.

```mathematica
likLin = BuildLikelihood["LEP linear", GetObservables["Current", "ZandWpole_ee"],
  "EFTtruncation" -> "Linear", "BuildPullTable" -> False];
qf = Chi2QuadraticForm[likLin, {CHD, CHWB}];  (* without a list: all variables *)
-Inverse[qf["Matrix"]] . qf["Linear"]/2  (* the best fit in the plane *)
Sqrt[Diagonal[Inverse[qf["Matrix"]]]]  (* one-sigma errors, others at 0 *)
```

**Gradient and Hessian, for a minimizer:**

```mathematica
vars = {CHD, CHWB, CHl3[1, 1]};
f = Chi2Function[lik, vars]; grad = Chi2Gradient[lik, vars];
FindMinimum[f[x], {x, {0., 0., 0.}}, Gradient :> grad[x],
  Method -> {"Newton", "Hessian" :> Chi2Hessian[lik, vars, x]}]
```

`x` is a vector here. This form works for every likelihood; when the $\chi^2$ is
quadratic in the variables, the one step above already gives the minimum. With
quadratic terms, $2H^{-1}$ at the minimum is a local approximation to the
covariance.

- A listed variable that the likelihood does not depend on (often a typo,
  such as `CHWBB`) stops with an ERROR and a suggestion. With
  `"AllowAbsent" -> True` such variables are ignored instead.
- To find the minimum of a slice, use `FindMinimum` or the lowest real
  stationary point, `Min[s /. NSolve[D[s, {vars}] == 0, vars, Reals]]`:
  `MinValue` sometimes returns a wrong value on these polynomials.
- `AddPriors`, `MergeLikelihoods` (when every input has arrays),
  `ExportLikelihood` and `ImportLikelihood` keep the arrays.
- `lik["Arrays"]` (or `Lookup[Normal[lik], "Arrays"]`) gives the arrays;
  `Lookup` does not take a likelihood itself.

**Threads.** While Maeli builds, fits or plots likelihoods, Mathematica uses at most
`$MaeliThreads` threads, by default 4 (or half the number of cores if that is
less). This was the best choice in our tests: more threads gave no further
gain, and on a busy computer they can slow Maeli down a lot. Set
`$MaeliThreads = 1` when many kernels run at the same time, or
`$MaeliThreads = Automatic` to remove the limit. Your own calculations are not
affected: between calls of Maeli, Mathematica uses its own setting.
`MaeliEvolve` and the other functions of the running, called directly, are not
limited either.

## Bounds and planes

**One coefficient at a time.** `SingleOperatorBounds` gives the interval of
each coefficient with every other variable at 0 (or at its `"Fixed"`
value); `BoundTable` puts the results of several likelihoods in a grid,
strongest bound first, with three significant figures (`"Digits"`; the cells
are text, so read numbers from `SingleOperatorBounds`). With several
likelihoods it ends with the best one, its observable and its limit
(`"Best" -> False` leaves these columns out and orders the rows by the first
likelihood's limit). `"SortBy"` chooses the order:
a likelihood's name or position (its limit, strongest first), `"Best"` (the
best limit, also with `"Best" -> False`) or `None` (the coefficients in the
order you gave). A number with an asterisk is a bound that is not plain,
for example one with two allowed intervals: `"Notes" -> True` adds a column
naming its likelihood and status.

```mathematica
ewpo = BuildLikelihood["EWPO", GetObservables["Current", "ZandWpole_ee"]];
top = BuildLikelihood["top", GetObservables["Current", "Top_LHC"]];
higgs = BuildLikelihood["Higgs", GetObservables["Current", "Higgs_LHC"]];

b = SingleOperatorBounds[ewpo, {CHD, CHWB}];  (* <|CHD -> <|...|>, CHWB -> ...|> *)
b[CHD]["Interval"]  (* the edges of the interval *)
b[CHD]["EffScale"]  (* 1/Sqrt[|edge|] in TeV, the weaker side *)
b[CHD]["Observables"]  (* the observable at each edge *)
SingleOperatorBounds[{ewpo, top}, {CHD}]  (* one association per likelihood *)
SingleOperatorBounds[ewpo]  (* every variable of the likelihood *)
First[SingleOperatorBounds[ewpo, {CHD}, "Details" -> True]]  (* the detailed row *)
BoundTable[{ewpo, top, higgs}, {CHD, CHWB, CuG[3, 3]}]
BoundTable[{ewpo, top}, {CHD}, "Sides" -> "Both", "Quantity" -> "Coefficient"]
```

The result gives for each coefficient its `"Interval"`,
its `"EffScale"` (for a Wilson coefficient, the scale in TeV of the weaker edge;
not for an SM-input shift or a model parameter), its `"Observables"` (with
`"ConstrainingObs" -> True`, the observable named at each edge, see below) and, when the
bound is not plain, its `"Status"` (the only key when there is no interval: `"no dependence"`,
`"unbounded"`, `"failed"`): check
it before reading the others. `"Details" -> True` gives detailed rows instead,
a flat list with one row per coefficient and likelihood (no `"Interval"`): the
scales (`"EffScale"`, `"EffScaleLower"`, `"EffScaleUpper"`), the reference minimum (`"Minimum"`,
`"Chi2Min"`), every allowed interval (`"Intervals"`), the edges (`"Lower"`,
`"Upper"`) and the observable at each (`"ObservableLower"`, `"ObservableUpper"`).

- The interval is where $\chi^2$ is less than `"DeltaChi2"` (default 4)
  above the minimum on the line. Where the $\chi^2$ on the line is a
  polynomial (always, unless `"ParametricSM" -> "Exact"`, an override
  or a model rule makes it otherwise) all real roots are found with 40 digits, so bounds of
  $10^{-4}$ and $10^{3}$ are equally accurate; otherwise (a model rule with
  `Sin`, `Exp`, ... of the parameter, say) the interval around the minimum
  nearest zero is found numerically (status `"numerical"`), by a fine scan
  with every peak refined: an excluded band is missed only when it lies with
  other wiggles inside one step of the scan.
- **`"Region" -> "SM"`** (default): the bound on the side of the SM point.
  With quadratic terms the line can have a second minimum far from zero;
  it is ignored when a barrier higher than `"DeltaChi2"` above $\chi^2(0)$
  separates it from zero. The edges quoted are those of the allowed
  interval that contains zero. If no allowed interval contains zero (the
  data prefer a non-zero value), they are the outermost edges of the
  allowed intervals in the region around zero, and they can enclose an
  excluded gap: for `CeW[3, 3]` in the LEP2 $W$ branching fractions, with
  `"EFTtruncation" -> "Quadratic"` (it enters only squared, so with the
  linear default it is not a variable), the allowed set is $[-5.23, -1.97] \cup [1.97, 5.23]$ and the quoted edges are
  $\pm 5.23$. **`"Global"`** gives the global confidence set on the line
  instead: the level counted from the lowest minimum and the outermost
  edges.
- `"Intervals"` (with `"Details" -> True`) lists every allowed interval,
  under both values: read it whenever `"Status"` appears. `"Status"` is `"ok"` (one interval that
  contains zero), `"zero excluded"` (one interval, both edges of one sign),
  `"disjoint"` (more than one allowed interval), `"no dependence"`,
  `"numerical"`, `"domain edge"` (an edge is where a rule or a prediction
  stops being a real number, such as $\sqrt{1-s^2}$ at $s = 1$, before the
  $\chi^2$ reaches the level: not a limit from the data), or `"failed"` / `"unbounded"`.
- `"Observables"` names, for each edge, the observable (or the prior) whose
  own row of the pull table ranks first there, by default the one whose
  $\chi^2$ rises most. This is an attribution: because of correlations, the
  data whose removal would weaken the bound most can be others. At an end at
  infinity, as for a limit on a mass, the entry is `None`. The observable comes with its bin
  under `"Bins"` (see *Pulls and diagnostics*; `"ConstrainingObs" -> False`
  skips it). A coefficient that none of the
  likelihoods has is an ERROR unless `"AllowAbsent" -> True`.

**All coefficients together.** `HessianMarginalize`
gives the bound on each listed variable with all the other listed variables
free (marginalized), for a likelihood that is Gaussian in them: built with
`"EFTtruncation" -> "Linear"` (the default), `"ParametricSM"` set to
`False` or `"Linear"`, and no `"Overrides"` (an override is used as given and
can make it refuse even when it is linear in them). Not for a likelihood built with `"Model"`, even with
affine rules: use the likelihood in its coefficients. For a Gaussian likelihood marginalizing and profiling
give the same interval. The SM-input shifts are marginalized when you list
them; without a list they stay at zero. Priors from `AddPriors` are included.

```mathematica
hm = HessianMarginalize[ewpo, {CHD, CHWB, CHl3[1, 1], CHl3[2, 2], Cll[1, 2, 2, 1]}];
(* keys "Marginalized", "Individual", "EffScale", "IndividualEffScale": *)
hm["Bounds"][CHD]
hm["BestFit"]; hm["Covariance"]; hm["Correlation"]
(* the constrained combinations, strongest first: *)
First[hm["Directions"]]  (* "Combination", "Interval", "EffScale" *)
(* limits on coefficients and on combinations; options "Quantity", "Digits",
   "SortBy", "Directions": *)
BoundTable[hm]
BoundTable[hm, "SortBy" -> None]  (* in the order of the variables *)
```

Directions the data do not constrain at all are **flat**: a variable with a
component along a flat direction has an infinite marginalized interval, and
`hm["FlatDirections"]` gives the combinations. They are found from the
response of the data, rows and columns scaled to unit length, below a
singular value of `"FlatTolerance"` (default $10^{-13}$), not from the
eigenvalues of the Hessian, which cannot tell weak directions from flat ones.
With every coefficient free most likelihoods have many: with the FCC-ee pole
data alone, 160 of the 178 directions are flat at NLO. A flavor symmetry,
fewer variables or priors remove them.

The other directions are under `hm["Directions"]`, also when some are flat:
the independent combinations of the coefficients that the data constrain (the
eigenvectors of the $\chi^2$ matrix, with listed SM-input shifts marginalized), each
with its interval and scale. They are uncorrelated, so their individual and
marginalized intervals are the same. They depend on the normalization of the
coefficients: absorbing a coupling into one of them changes the directions, not
the bounds on the other coefficients. Directions bounded more weakly than
`"WeakScale"` (default 0.5 TeV, i.e. $|c|$ above 4) are listed again under
`hm["WeakDirections"]`. Their number is not the number of coefficients with
such a bound: one weak direction weakens every coefficient that has a part in
it. The note printed by the function gives both. A direction weaker than about
a millionth of the strongest scale is in effect unconstrained: its numbers are
only orders of magnitude, and the note says how many there are. Use this function,
not the inverse of the matrix of `Chi2QuadraticForm` or `Chi2Hessian`, when weak
directions matter: a matrix of machine numbers cannot hold very strong and very
weak directions at once. Other options: `"DeltaChi2"` (default 4), `"Fixed"`,
`"AllowAbsent"`.

**Profiled variables.** With `"Profile"` the
functions `Chi2Function`, `Chi2Gradient`, `DeltaChi2` and `DeltaChi2Plot`
minimize $\chi^2$ over the named variables at every point, instead of holding
them at 0 or at their `"Fixed"` values. `"Profile" -> "SMInputs"` names the
SM-input shifts of the likelihood that are neither listed nor fixed; a list
names variables, and may contain `"SMInputs"`. The likelihood needs
`"ParametricSM" -> "Linear"` for the shifts, and priors (`AddPriors`) on those
that the data leave free. (To have the SM inputs profiled in every function,
bounds included, build with `"SMInputPriors"`; see *Integrating the inputs out*.)

```mathematica
(* a model in a coupling kp and a mass M on the FCC-ee pole data, the inputs
   free, with priors. M is in TeV here: without running no scale in GeV enters *)
pole = GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S1"];
lik = AddPriors[BuildLikelihood["model", pole, "Model" -> {CHD -> -kp kp/(M M)},
  "ParametricSM" -> "Linear"], SMInputPriorsFCCee];
f = Chi2Function[lik, {kp, M}, "Profile" -> "SMInputs",
  "Fixed" -> {SMP["dMH"] -> 0}];
f[1., 20.]  (* chi2 minimized over dMZ, dmt, dalphas, dalphaMZ *)
Chi2Function[lik, {kp, M}, {1., 20.}, "Profile" -> "SMInputs",
  "Fixed" -> {SMP["dMH"] -> 0}, "Details" -> True]
(* <|"Chi2" -> ..., "Profiled" -> {SMP["dMZ"] -> ..., ...}|> *)
DeltaChi2Plot[{lik, lik}, {kp, 0.1, 3}, {M, 2, 60},
  "Profile" -> {None, "SMInputs"}, "Fixed" -> {SMP["dMH"] -> 0},
  PlotLegends -> {"inputs fixed", "inputs profiled"}]
```

The predictions must be linear in the profiled variables, so that the
minimum is a closed form. This is the case for

- SM-input shifts with `"ParametricSM" -> "Linear"`;
- coefficients with the default `"EFTtruncation" -> "Linear"`, also when they
  are run to a fixed high scale, or to a symbolic one given in `"Fixed"`.

With `"EFTtruncation" -> "Quadratic"` a coefficient can be profiled when the
predictions contain neither its square nor its product with a listed or
another profiled variable (a product with a fixed one is allowed). An
`"Overrides"` expression that contains a profiled variable must be a
polynomial and meet the same condition. Anything else is an ERROR. A parameter of a
model cannot be profiled, and without `"Model"` a symbolic high scale must have
its value in `"Fixed"`. A direction of the profiled variables that neither the
data nor a prior constrain is an ERROR, as is a profiled variable that is also listed or fixed. Each point costs the residual and one value at the profiled minimum; the gradient
(`Chi2Gradient`) is that of $\chi^2$ at the profiled minimum. In a plane, one
`"Profile"` applies to every likelihood, or give one entry per likelihood
(`None`, `"SMInputs"` or a list); with `"Combine" -> True` the summed $\chi^2$
is profiled once, so the entries must agree. `DeltaChi2` then has the key
`"Profile"`. `SingleOperatorBounds` and `BoundTable` hold every other variable
fixed by definition; for bounds with the others free use `HessianMarginalize`,
and for bounds with only the SM inputs free build with `"SMInputPriors"`.

**Regions in a plane.** `DeltaChi2Plot` draws, for each likelihood, the
region where $\chi^2 - \chi^2_{\min}$ is below `"DeltaChi2"` (default 5.99,
95% CL for two parameters; a list gives nested regions); `DeltaChi2` returns
the minimum and the expression instead of a figure.

```mathematica
(* higgs, top and ewpo as under "One coefficient at a time" *)
DeltaChi2Plot[higgs, {CuH[3, 3], -3, 3}, {CHbox, -3, 3}]
DeltaChi2Plot[{higgs, top, ewpo}, {CuH[3, 3], -3, 3}, {CHbox, -3, 3},
  "Combine" -> True]
DeltaChi2Plot[{higgs, top}, {CHG, CuG[3, 3]}]  (* ranges chosen from the regions *)
(* a model: mass and coupling on log axes *)
DeltaChi2Plot[higgs, {M, 1, 20}, {y, 0.05, 4},
  "Model" -> {CuH[3, 3] -> -Power[y/M, 2], CHbox -> 0.3 Power[y, 4]/Power[M, 2]},
  ScalingFunctions -> {"Log", "Log"}]
DeltaChi2[higgs, {CuH[3, 3], CHbox}]  (* "Minimum", "Chi2Min", "DeltaChi2", ... *)
```

- The plane is two variables of the likelihoods, every other one at 0 or
  `"Fixed"` (or minimized over at every point when `"Profile"` names it), or two parameters of a model
  (`"Model" -> {coefficient -> expression, ...}`, ranges required).
- Each likelihood has its own minimum; `"Combine" -> True` adds the region
  of the summed $\chi^2$ (the likelihoods must be compatible as for
  `MergeLikelihoods`).
- **`"Region" -> "SM"`** (default, both functions): on a plane of coefficients with
  quadratic EFT terms the level is counted from the lowest $\chi^2$ on the side
  of the SM point, as `SingleOperatorBounds` does on a line: in the connected
  region around the SM point where $\chi^2$ is below $\chi^2_{\rm SM}$ plus the
  largest `"DeltaChi2"`. A lower minimum behind a barrier higher than that (a
  second well, such as the sign flip of the $h \to \gamma\gamma$ amplitude in
  the plane of `CHB` and `CHW`) is not the reference; `DeltaChi2` lists it under
  `"OtherMinima"`, and its patch is drawn if it lies in the panel below the
  level. **`"Global"`** counts from the lowest minimum in the plane. On Asimov
  data the level is counted from $\chi^2_{\rm SM}$ (the other wells are still
  listed under `"OtherMinima"`).
- **Planes where `"Region"` has no effect:** planes of a model, of a symbolic
  scale or of a $\chi^2$ that is not a polynomial count from the lowest $\chi^2$
  in the plotted rectangle or at the SM point. The SM point is always a
  candidate, also when it lies outside the rectangle; for a model it is the point
  where the model decouples, with the position `Missing["Decoupling"]`. The key
  `"Region"` of `DeltaChi2` says which rule was used.
- **A valley that reaches far out** (in the Higgs planes of two lepton currents
  to $|c| \sim 10^6$ and beyond): the reference is computed exactly from the
  stored arrays, while `"Function"`, `"DeltaChi2"` and the drawn region use the
  polynomial in machine numbers, which a NOTE says is not reliable there. Where
  machine numbers cannot hold the position to the precision the $\chi^2$ needs,
  `"Minimum"` (and an entry of `"OtherMinima"`) comes with more digits, with a
  NOTE; `Chi2Function`, which works in machine numbers, does not reproduce the
  minimum there. `DeltaChi2Plot` then needs the ranges of the two parameters
  (without them: an ERROR), and `"MinimumRegion"` gives a reference inside a
  rectangle instead.
- **A plane on which a $\chi^2$ depends on neither parameter:** a given
  `"Minimum"` is used, otherwise the constant value of the plane (on a plane of
  model parameters the lower of that constant and the SM point).
- **How the minimum is found:** exactly where the $\chi^2$ is a polynomial in the
  plane (all stationary points are found); a model is exact in the parameter in
  which it is a polynomial and sampled in the other. A model that is a polynomial
  in neither parameter (e.g. `Sin[theta]`), or a $\chi^2$ that is not a
  polynomial, is searched on a grid followed by local searches
  (`"Method" -> "grid and local search"`), with a NOTE. `"Minimum" -> "SM"` or a number skips
  the search.
- `"Logo" -> True` puts the Maeli logo in the lower right corner of the frame;
  give another corner as `{Left, Top}`, or the position of its lower left corner as
  `Scaled[{x, y}]`, from `{0, 0}` to `{1, 1}` across the frame. It is off by default.
- Other options: `"Filling"`, `"BestFit"`, `"SMPoint"`, `PlotStyle`,
  `PlotLegends`, `PlotPoints`, `ScalingFunctions` and every option of
  `Graphics`. Labels such as `CuH[3,3]` become $C_{uH}^{33}$, set by
  `pdflatex` when it is installed. Install Ghostscript (`gs`, version 9.15 or later)
  too: Maeli uses it to turn the letters into outlines. Without it Mathematica 12.1
  sets the labels itself, and later versions show a formula of your own as an image.
  Without `pdflatex` Mathematica sets the labels in every version. In a formula of
  your own use LaTeX's commands, such as `\times` or `\mu`: a formula with a typed
  special character is set by Mathematica.
- The numbers and the legend are in the font CMU Serif, which matches the labels
  of LaTeX, when it is installed, otherwise in Times. To install it, open the two
  `.otf` files in Maeli's folder `fonts` and restart Mathematica. For another font
  give `LabelStyle` (the legend, and labels not set by LaTeX) and `FrameTicksStyle`
  (the numbers). In a script Maeli cannot see which fonts
  are installed and always asks for CMU Serif.
- The look: each region is filled opaque in a light shade of its color
  (the colors of Mathematica 15's plots), the largest area painted first,
  so where regions overlap the smaller one lies on top, and every edge is
  drawn in its full color on top. Nested levels
  (`"DeltaChi2" -> {2.30, 5.99}`) get a deeper shade inside. `"Filling" -> 0.25` (any number), or
  an `Opacity` in `PlotStyle`, gives translucent fillings of that opacity
  instead.

Neither function profiles the other coefficients unless `"Profile"` names
them (they are held at 0 or at their `"Fixed"` values), and neither judges
the validity of the EFT at the scales it reports.

## SM input parameters and priors

The SM predictions of the Z- and W-pole observables depend on five input
parameters: $m_Z$, $m_t$, $m_H$, $\alpha_s(m_Z)$ and $\alpha(m_Z^2)$. By
default they are fixed at their PDG 2025 values. With `"ParametricSM"` they
become variables of the $\chi^2$, next to the Wilson coefficients:

```mathematica
blocks = GetObservables["Future", "ZandWpole_ee"];
lik = BuildLikelihood["fcc", blocks, "ParametricSM" -> "Linear"];
(* the five variables:
   SMP["dMZ"], SMP["dmt"], SMP["dMH"], SMP["dalphas"], SMP["dalphaMZ"] *)
SMInputShifts
(* the reference point: {SMP["MZ"] -> 91.188, SMP["mt"] -> 172.56, ...} *)
SMInputsPDG2025
```

- **The variables are fractional shifts:** $x = x_0\thinspace (1 + \delta x)$, with
  $\delta x = 0$ at the reference point. A shift of 10 MeV in $m_t$ is
  `SMP["dmt"] -> 0.010/172.56`.
- **$\alpha(m_Z^2)$ is the on-shell coupling,** $1/\alpha(m_Z^2) = 128.940$,
  not the $\overline{\rm MS}$ one.
- **The bottom and charm masses are held fixed at their own scale,**
  $\bar m_b(\bar m_b)$ and $\bar m_c(\bar m_c)$: their running
  to $m_Z$ is part of the $\alpha_s$ dependence of the hadronic widths and
  ratios.
- **Only the SM predictions vary:** the dependence on the Wilson
  coefficients stays at its fixed input point (for the pole observables the
  point of the published one-loop tables; see `docs/DataSources.md`).
- **Which data respond:** the Z- and W-pole observables of both eras, the
  Z-pole angular ratios and the top-threshold scan (below).
  `Higgs_LHC`, `Top_LHC` and the other `AbovePole_ee` blocks do not depend
  on the inputs.
- **Setting the Wilson coefficients only:** `lik["Variables"]` now contains
  the shifts. `Thread[lik["Variables"] -> 0]` is still the SM point, but to
  act on the coefficients alone use
  `Complement[lik["Variables"], SMInputShifts]`.

| `"ParametricSM"` | SM prediction |
|---|---|
| `"Linear"` (or `True`) | first order in the shifts; with `"EFTtruncation" -> "Linear"` the $\chi^2$ is exactly quadratic |
| `"Quadratic"` | second order |
| `"Exact"` | the full closed-form dependence |

The angular ratios respond at first order in every mode. A misspelled mode
stops with an ERROR.

### Priors on the inputs

`AddPriors` acts on the input shifts as on Wilson coefficients. Two sets
are provided, as associations of fractional one-sigma errors:

| Set | Content |
|---|---|
| `SMInputPriorsPDG2025` | today's uncertainties: $m_Z$ 2.0 MeV, $m_t$ 610 MeV, $m_H$ 110 MeV, $\alpha_s$ 0.0009, $\alpha(m_Z^2)$ $1.1\times10^{-4}$ relative |
| `SMInputPriorsFCCee` | $m_Z$ 0.1 MeV, $m_t$ 250 MeV, $m_H$ 3.95 MeV, $\alpha_s$ 0.0001, $\alpha(m_Z^2)$ $10^{-5}$ relative |

The future set holds only determinations that are
**not** blocks of the data tree, so adding it never counts a measurement twice: $m_Z$ from the
lineshape scan, $m_t$ from the HL-LHC, $m_H$ from the recoil mass, and
$\alpha_s$ and $\alpha(m_Z^2)$ from lattice QCD. The FCC-ee threshold scan
and the on-peak determination of $\alpha(m_Z^2)$ are blocks
(`FCCee_tt_threshold`, `Zpole_Rel_angular_ratios`), not priors. The $m_t$,
$\alpha_s$ and $\alpha(m_Z^2)$ entries are benchmarks: 250 MeV is the theory
part of the HL-LHC projection for the pole mass (0.5 GeV in total),
$10^{-4}$ rounds down the long-term lattice projection for $\alpha_s$ (0.1%),
and $10^{-5}$ is the optimistic lattice target for $\alpha(m_Z^2)$;
sources and alternatives are in `docs/DataSources.md`.

The current pole data contain no $m_Z$ measurement: the eight LEP lineshape
observables are the marginal over $m_Z$ of the LEP fit. The $m_Z$ of
`SMInputPriorsPDG2025` is mostly that fit, and its correlation with the eight
observables is not kept (about 0.4 MeV on $m_Z$ fitted to the lineshape alone); nothing is counted
twice.

You can use your own numbers, or change a set:

```mathematica
(* your own: 0.1 MeV on m_Z, 50 MeV on m_t *)
mine = <|SMP["dMZ"] -> 0.0001/91.188, SMP["dmt"] -> 0.050/172.56|>;
likP = AddPriors[lik, mine];
(* a set with one entry replaced, and with one entry left out *)
likP = AddPriors[lik, Append[SMInputPriorsFCCee, SMP["dalphaMZ"] -> 0.00003]];
likP = AddPriors[lik, KeyDrop[SMInputPriorsFCCee, SMP["dmt"]]];
```

**A prior on a combination.** The left side of a
prior can be a linear combination of variables with real coefficients and no
constant; it adds $((a\cdot v-\mu)/\sigma)^2$. For example, as an optional
replacement for the pole-mass prior of `SMInputPriorsFCCee` (which is on
`SMP["dmt"]` alone), the top-mass prior can be put on the
potential-subtracted mass that a threshold scan measures,
$m_t^{\rm PS} = m_t^{\rm pole} - S(\alpha_s)$ with $S = 1.7546$ GeV at the
reference point and $dS/d\alpha_s = B = 25.447$ GeV. Its change to first order,
$\delta m_t^{\rm PS} = \delta m_t^{\rm pole} - B\thinspace \delta\alpha_s$, is in Maeli's
fractional shifts (each divided by its reference value)
`SMP["dmt"] - (B alphas/mt) SMP["dalphas"]`:

```mathematica
mt = 172.56; as = 0.1177;
likPS = AddPriors[lik, Join[Normal[KeyDrop[SMInputPriorsFCCee, SMP["dmt"]]],
  {SMP["dmt"] - 25.447 as/mt SMP["dalphas"] -> 0.250/mt}]];
```

The PS-mass prior replaces the pole-mass entry of `SMInputPriorsFCCee` (the
`KeyDrop` above); added to it, the top mass would be constrained twice. Such a
prior cannot be added with `AddPriors` to a likelihood with a symbolic high scale;
in `"SMInputPriors"` (below) it can be used there too.
On a likelihood built with `"Model"` it may hold SM
input shifts and other variables, but not a parameter of the model.

### Integrating the inputs out

When the inputs are not what you want to study, let the build remove them:
`"SMInputPriors"` takes a prior set (or rules of the same form as for
`AddPriors`, combinations included) and integrates the inputs out.

```mathematica
pole = GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S1"];
held = BuildLikelihood["inputs held", pole];
free = BuildLikelihood["inputs free", pole,
  "SMInputPriors" -> SMInputPriorsFCCee];
SingleOperatorBounds[{held, free}, {CHD}]
(* effective scale 56.8 TeV with the inputs held, 26.3 TeV with them free *)
```

The result depends on the Wilson coefficients only, and every function treats
it as any other likelihood: bounds, tables, planes, models, running and flavor
symmetries all include the uncertainty from the inputs, with no extra option.

- **What is computed.** The predictions are linear in the shifts, so the
  minimum of $\chi^2$ over them has a closed form: the covariance $\Sigma$ of
  the data becomes $\Sigma + S P S^T$, with $S$ the response of the
  predictions to the inputs and $P$ the covariance of the priors. A prior with
  a mean $\mu$ also shifts the predictions by $S\mu$. The result is exact,
  also with `"EFTtruncation" -> "Quadratic"`, and equals
  `"ParametricSM" -> "Linear"` with `AddPriors` and `"Profile" -> "SMInputs"`.
- **Priors.** Every input that the data depend on needs one, which prevents an
  input from being left free by accident. A wide prior (`sigma = 1`) leaves an
  input to the data.
- **Merging.** Build every likelihood that depends on the inputs with the same
  `"SMInputPriors"`. `MergeLikelihoods` then recomputes the joint covariance,
  so the priors count once and the order does not matter. Likelihoods that do
  not depend on the inputs (`Higgs_LHC`, `Top_LHC`) merge with or without the
  option; anything else is an ERROR. `"Combine" -> True` in a plane adds
  $\chi^2$ functions and so takes only one likelihood that depends on the
  inputs: merge them first.
- **The fitted inputs.** `Chi2Function[free, {CHD}, {0.0015}, "Details" -> True]`
  also returns the values of the shifts at the minimum.
- **Pull rows** contain the uncertainty from the inputs on each observable
  alone. The inputs also correlate the observables, which acts in $\chi^2$
  only, so the rows do not add up to it. Data that fix an input can tighten a
  bound a lot without being named at its edge: the threshold scan (below) has
  no Wilson coefficients and its row does not change, but adding it to the
  example above raises the scale from 26.3 to 46.2 TeV.

The shifts are no longer variables, so they cannot be listed, fixed or given
another prior. To fit or scan them, keep them with `"ParametricSM"`.

### The top-threshold scan

`FCCee_tt_threshold` (era `"Future"`, class `AbovePole_ee`, subclass
`tt_threshold`) is the FCC-ee scan of the $t\bar t$ production threshold,
stored as a joint measurement of $m_t$ and $\alpha_s(m_Z)$ with their
correlation (errors 25 MeV and $5\times10^{-4}$, correlation 0.97; 6.4 MeV
on the mass at fixed $\alpha_s$).

- It has no Wilson coefficients and acts only with `"ParametricSM"` or
  `"SMInputPriors"`; without them the block contributes nothing.
- There is one block per theory scenario (`EWPOTheory`), with a 25 MeV
  theory error on the mass in S0 and S1.
- The mass is the pole mass **defined** by the fixed-order relation to the
  potential-subtracted mass that the scan measures. Because that relation
  depends on $\alpha_s$, the error on the pole mass is larger than the
  13 MeV on the potential-subtracted mass.
- A top Yukawa coupling and width as in the SM are assumed.

### Example: the top mass from FCC-ee

```mathematica
pole = GetObservables["Future", "ZandWpole_ee", EWPOTheory -> "S3"];
thr = GetObservables["Future", "AbovePole_ee", "tt_threshold", EWPOTheory -> "S3"];
build[blocks_] := BuildLikelihood["fcc", blocks,
  "ParametricSM" -> "Linear", "BuildPullTable" -> False];
(* absolute errors on the five inputs, in the order of SMInputShifts,
   for an SM fit: inputs free, Wilson coefficients zero *)
sigma[lik_] := Module[{wcs, chi2, H},
  wcs = Complement[lik["Variables"], SMInputShifts];
  chi2 = lik["Chi2"] /. Thread[wcs -> 0];
  H = D[chi2, {SMInputShifts, 2}] /. Thread[SMInputShifts -> 0];
  Sqrt[2 Diagonal[Inverse[N[H]]]] Values[SMInputsPDG2025]];

(* the error on m_t in GeV: pole data alone, with the prior set, and
   with the threshold scan as well *)
sigma[build[pole]][[2]]  (* 0.0116 *)
sigma[AddPriors[build[pole], SMInputPriorsFCCee]][[2]]  (* 0.0111 *)
sigma[AddPriors[build[Join[pole, thr]], SMInputPriorsFCCee]][[2]]  (* 0.0055 *)
```

These numbers are for the scenario without theory errors (S3). In the
default scenario S1 the last two become 68 MeV and 24 MeV.

## RGE running

Give a high scale in GeV:

```mathematica
blocks = GetObservables["Current", "Top_LHC", {"tt", "4top"}];
BuildLikelihood["at 4 TeV", blocks, "HiScale" -> 4000.]
BuildLikelihood["two operators", blocks, "HiScale" -> 4000.,
  "Coefficients" -> {Cuu[3, 3, 3, 3], Cqu1[3, 3, 3, 3]}]
```

Maeli then runs every coefficient of each prediction from the observable's
scale (its `"Scale"`) to the high scale, with its own evolution of all
dimension-six coefficients, and the result is a $\chi^2$ in the
coefficients at the high scale.

- `"RGLoopOrder" -> 2` (default) or `1`. The anomalous dimensions of both
  orders are those of arXiv:2601.19974 (`docs/DataSources.md` lists its other
  sources).
- `"Coefficients" -> All` (default) or a list: the coefficients that are
  not zero at the high scale. With `All` the likelihood depends on every
  coefficient that reaches the data through the running, which can be
  several hundred; a list keeps it small and fast.
- `"FlavorSymmetry" -> "U2^5"` (a preset or a list of factors, see
  *Flavor symmetries*): the variables are the invariant parameters of the
  symmetry at the high scale. Maeli runs all coefficients and imposes the
  symmetry last; at a numerical high scale the result equals
  `ImposeFlavorSymmetry` applied to the likelihood in all coefficients.
  With a symbolic high scale, or together with `"Coefficients"`, this
  option is the only route (`ImposeFlavorSymmetry` on such a likelihood is
  an ERROR). With it, `"Coefficients"` takes a list of the symmetry's
  parameters.
- The scale must lie between 10 GeV and $5\times10^{19}$ GeV.
- Conventions: Warsaw basis with DsixTools' names and symmetric flavor
  conventions; flavor basis fixed and down-aligned at $M_Z$; imaginary
  parts zero at the high scale. Below $M_Z$ the same equations are used
  with nothing decoupled.
- Two likelihoods that Maeli ran itself can be merged only if they were run
  to the same scale at the same loop order with the same `"Coefficients"`;
  one of them cannot be merged with one that was not run or was run with a
  function of yours. Likelihoods run with two different functions of yours
  merge with a warning.
- A name in `"Coefficients"` must be an independent component of the
  coefficients (`CHq1[1, 2]` is one, `CHq1[2, 1]` is not). Coefficients that
  an entry of `"Overrides"` names are selected in the same way; a symbol of
  your own in an override stays.
- `"BypassRGE" -> True` switches the running off for one build.

### The high scale as a variable

`"HiScale"` can also be a symbol. The likelihood is then built once, the
scale is one of its variables, and a new value costs milliseconds where a
build at a number takes seconds:

```mathematica
lik = BuildLikelihood["Higgs", GetObservables["Current", "Higgs_LHC"],
  "HiScale" -> L, "Coefficients" -> {CG, CHG, CuH[3, 3]}];
lik["HiScale"]  (* L *)
Chi2Function[lik, {L, CG, CHG}, {3000., 0.1, 0.01}]  (* the scale as an argument *)
SingleOperatorBounds[lik, {CG}, "Fixed" -> {L -> 3000.}]  (* or fixed *)
DeltaChi2Plot[lik, {CG, -1, 1}, {L, 1000, 100000},
  ScalingFunctions -> {None, "Log"}]  (* the scale as an axis; see below *)
```

- The scale has no default value. Every function needs it: `L -> number`
  in `"Fixed"`, or in the point of `EvalPullTable` and `ConstrainingObs`, or
  in the list of `Chi2Slice`; `Chi2Function` also takes it as one of its
  variables, and `DeltaChi2` / `DeltaChi2Plot` as one of the two parameters
  of the plane (give the ranges). Without a value, or outside 10 GeV to
  $5\times10^{19}$ GeV, the call is an error.
- The results are those of a build at that number, to rounding.
- The variables are fixed when the likelihood is built: every coefficient
  that reaches the data at some scale. At a particular scale one of them
  may have no effect; a build at that number would simply not list it.
- The coefficients keep their units of $1/\mathrm{TeV}^2$: the scale is
  where they are defined, not the scale that suppresses them.
- Give `"Coefficients"`: with all coefficients the functions of the scale
  are large (hundreds of MB for many observables). They are kept in memory
  up to 1 GB (`$ScaleArrayMaxBytes`), not in the likelihood: a likelihood
  read from a file makes them again in a few seconds.
- When it is of moderate size (at most 2 MB, a few coefficients), `lik["Chi2"]` is written out: a
  sum of squares, each with one function of the scale per coefficient, shown
  as `MaeliEvolveScaleFunction[CHD, term 3][L]` (terms quadratic in the
  predictions have more). A likelihood that has it carries these functions
  into a file; `"SymbolicChi2" -> False` leaves it out, and `True` writes it
  whatever its size, provided the functions of the scale fit in memory
  (`$ScaleArrayMaxBytes`).
- In a plane with the scale, the level is counted from the lowest $\chi^2$
  in the plotted rectangle or at the SM point (see *Regions in a plane*;
  `"Region"` has no effect there). In the example above that lowest
  $\chi^2$ lies on an edge of the rectangle, $L = 100$ TeV: a NOTE says so, and the
  level then depends on the ranges. With projected data that is the Standard Model point,
  whatever the scale, so choose ranges that contain zero for the coefficient
  (or set the level with `"Minimum"`).
- Derivatives with respect to the scale: `Chi2Gradient` and `Chi2Hessian`
  take it among their variables, from the stored functions of the scale.
  Those are not kept above `$ScaleArrayMaxBytes`; then such a derivative is
  an ERROR, while `Chi2Function` and derivatives at a fixed scale still work.
- Two such likelihoods merge only with the same symbol for the scale.

Two-loop running matters most for coefficients that reach the data only
through the running, where its terms can be the leading effect. The
predictions themselves are at the order stated for each data set, so
two-loop running adds the next-to-leading logarithms without the finite
one-loop terms that come with them, and only the sum of the two is
independent of the renormalization scale and scheme. A bound that comes from a
two-loop mixing alone is therefore indicative: quote the loop order with
it, and compare with `"RGLoopOrder" -> 1`. (For $C_G$ in gluon fusion, the
largest such effect in the Higgs data, the complete result is in U. Haisch,
arXiv:2503.06249; use its version 3, which corrects Eq. (5.4) of the journal
version.)

The same evolution can be used on its own:

```mathematica
MaeliEvolve[CHD, 91.1876, 3000.]  (* CHD at m_Z from all coefficients at 3 TeV *)
MaeliEvolve[CHD, 91.1876, 3000., "RGLoopOrder" -> 1]
(* a symbolic high scale: *)
MaeliEvolve[CHD, 240., L, "Sources" -> {CHu[3, 3], Cuu[3, 3, 3, 3]}]
```

The result is linear in the coefficients at the high scale (complex ones
appear as `c` and `Conjugate[c]`). With a symbolic high scale each
multiplier is a function of it that evaluates when a number is given.
`MaeliEvolveMatrix` returns the same as a numerical matrix and
`MaeliEvolveInfo[]` lists the variables, the range and the data files. `Chop`
removes everything below $10^{-10}$, also small mixings that are physical: use it
for display, or where that does not matter.

The Standard Model couplings on the trajectory of this running are available
too, for matching results that contain them at the matching scale:

```mathematica
MaeliSMCoupling["yt", 3000.]  (* 0.8100888677: the top Yukawa at 3 TeV *)
MaeliSMCoupling["gs", M]  (* stays unevaluated until M is a number *)
D[MaeliSMCoupling["yt", M], M]  (* derivatives with respect to the scale work *)
```

The names are `"g"`, `"gp"`, `"gs"`, `"lambda"`, `"yt"`, `"yb"`, `"ytau"`
(the largest singular values of the Yukawa matrices) and `"Gu"`, `"Gd"`,
`"Ge"` (the Yukawa matrices in the flavor basis of the running); the scale
is in GeV, from 10 GeV to 5e19 GeV. `D` also works on the multipliers of
`MaeliEvolve` with a symbolic high scale.

### Models

With `"Model"` the likelihood is a function of the parameters of a model.
Give its matching rules: the coefficients at the high scale as expressions
in the parameters.

```mathematica
rules = {CHq1[3, 3] -> Power[y, 2]/4 Power[1000/M, 2],
  CHq3[3, 3] -> -Power[y, 2]/4 Power[1000/M, 2],
  CuH[3, 3] -> MaeliSMCoupling["yt", M] Power[y, 2]/2 Power[1000/M, 2]};
lik = BuildLikelihood["top partner", GetObservables["Future", "ZandWpole_ee"],
  "Model" -> rules, "HiScale" -> M];
lik["Variables"]  (* {M, y} *)
Chi2Function[lik, {M, y}, {3000., 1.}]
SingleOperatorBounds[lik, {M}, "Fixed" -> {y -> 1.}]  (* the limit on M *)
SingleOperatorBounds[lik, {y}, "Fixed" -> {M -> 3000.}]  (* y at M = 3 TeV *)
DeltaChi2Plot[lik, {M, 500., 100000.}, {y, 0.1, 3.},
  ScalingFunctions -> {"Log", "Log"}]
```

- The left-hand sides are the coefficients that are not zero at the high
  scale (independent components, as for `"Coefficients"`); every other
  coefficient is zero there. With `"FlavorSymmetry"` they are parameters
  of the symmetry. `"Model"` cannot be combined with `"Coefficients"` or
  `"RGEFunc"`.
- Units are yours: coefficients in $1/\mathrm{TeV}^2$ and scales in GeV,
  hence `Power[1000/M, 2]` for a mass in GeV.
- `"HiScale"` is the matching scale: a number, a parameter of the model
  (`M`), an expression in the parameters (`2 M`), or absent (no running:
  the rules then give the coefficients at the observables' scales). The
  parameters are the couplings and masses at the matching scale; they are
  not run.
- The parameters are the symbols of the right-hand sides. A right-hand
  side may contain numerical functions (`MaeliSMCoupling`, an interpolating
  function, a function of yours) and must be a real number once the
  parameters have values. One-loop rules are written out with their
  $1/(16\pi^2)$, logarithms and SM couplings at the matching scale; in a
  result of Matchete or SOLD replace `hbar -> 1/(16 Pi^2)` or
  `onelooporder -> 1` first.
- A parameter at which the rules cannot be evaluated at 0 (a mass in
  `Power[1000/M, 2]`), or which at 0 puts the scale outside 10 GeV to
  $5\times10^{19}$ GeV (a free symbol as the scale, a mass that is also the
  scale), has no default value: give it in `"Fixed"` or as a variable, else
  the call is an error. Any other parameter is 0 when it is not given.
- Every function but `HessianMarginalize` and `ImposeFlavorSymmetry` takes a
  model likelihood (those two refuse it even for affine rules: use the
  likelihood in its coefficients, or give `"FlavorSymmetry"` to the build):
  `Chi2Function`, `Chi2Gradient`
  and `Chi2Hessian` (through the rules and the scale), `Chi2Slice`,
  `Chi2QuadraticForm` (when the $\chi^2$ is quadratic in the listed
  parameters: affine rules, no quadratic term of the predictions in their
  coefficients, and a scale that does not depend on them),
  `SingleOperatorBounds`, `BoundTable`, `EvalPullTable`, `AddPriors` (on
  parameters and SM input shifts), files and merges of likelihoods of the
  same model. `lik["Chi2"]` is the $\chi^2$ as a formula in the parameters
  when it is of moderate size (at most 2 MB): not, for example, with
  hundreds of rules and a scale that is a parameter. Then `Chi2Function` gives the
  $\chi^2$ at any point, and `Chi2Slice[lik, {M -> 3000., y}]` a formula in
  the other parameters (a parameter of the scale must be a number on the
  slice).
- **The limit on a mass.** Bounding a parameter without a default value
  gives a lower limit, with the Standard Model at infinite mass as the
  reference: the first edge of `"Interval"` is the limit and the second is
  `Infinity`. Quote it only when no `"Status"` is given: then the allowed
  values are one interval that reaches infinite mass, and its lower edge is a
  point where the $\chi^2$ crosses the level. The level is counted from the
  lowest $\chi^2$ on the side of infinite mass, which can lie at a finite mass. With the status `"below range"`
  the allowed values reach the bottom of the search range, and the first edge
  is that bottom, not a limit: lower the range and repeat. `"zero excluded"`:
  the data exclude the SM on that line and the allowed values are a finite
  window. `"disjoint"`: several intervals, listed in `"Intervals"` (with
  `"Details" -> True`).
  The search range is `"MassRange"`, in the units of the parameter. Its
  default, `{250., 2.5*^19}`, is meant for a mass in GeV; for a mass in TeV
  give `"MassRange" -> {0.25, 2.5*^16}` (the default would start the search at
  250 TeV). The model must decouple at the top of that range, and a
  prior on the bounded parameter is not allowed (else the call is an error).
  `BoundTable` shows the limit with `"Quantity" -> "Coefficient"` (the
  default, a scale in TeV, is `--` for a mass).
- **Planes.** In a plane of two parameters the ranges are required, the
  level is counted from the lowest $\chi^2$ in the plotted rectangle (the SM
  point always a candidate), and the filled side is the EXCLUDED one, so
  that white is allowed by every region shown; `"Filling" -> "Allowed"`
  fills the allowed side.
- The matching scale of a model is its `"HiScale"`. Varying it by hand
  (`"HiScale" -> k M` with the rules at $k M$) also changes the meaning of
  the parameters at one loop, so it is not a scale uncertainty by itself.

### A running function of your own

To use another code (for example DsixTools), pass a function as well. Load
such a package first, in a fresh kernel, and Maeli after it:

```mathematica
Needs["DsixTools`"];  (* first *)
Get["Maeli/Maeli.m"];
```

Maeli's coefficient symbols (`CHD`, ...) are then DsixTools' own. Loaded
after Maeli, DsixTools makes coefficient symbols of its own that shadow
Maeli's (`CHD::shdw` messages), its functions do not recognize the
coefficients of Maeli's data (`SMEFTEvolve::NoWC`), and the build stops with
an ERROR.

```mathematica
f[c_, lo_, hi_] := Chop[SMEFTEvolve[c, lo, hi] /. Complex[re_, _] :> re];
blocks = GetObservables["Current", "ZandWpole_ee"];
BuildLikelihood["with my RGE", blocks, "RGEFunc" -> f, "HiScale" -> 4000.]
```

`f[c, lowScale, highScale]` must return the coefficient `c` at the
observable's scale as a linear combination of coefficients at
`highScale`. `"Coefficients"` and `"FlavorSymmetry"` cannot be combined
with it: set coefficients to zero inside `f`, and impose a symmetry
afterwards with `ImposeFlavorSymmetry` (*Flavor symmetries*). `"Parallel" -> True` evaluates `f` on
parallel kernels (load your RGE package there with
``"ParallelInit" -> Hold[Needs["DsixTools`"]]``).

If `f` does not give an expression in the coefficients (it is not defined
in this session, or not for one coefficient, or it returns `$Failed`),
the build stops with an ERROR naming the coefficient. DsixTools' results
contain complex numbers: the `f` above keeps their real parts, which gives the
same result as `ComplexExpand[Re[...]]` several times faster. If you set other coefficients to zero in `f`, give those rules as
a `Dispatch` table.

### The Mainz basis

The two-loop anomalous dimensions of
arXiv:2601.19974 were computed in that paper's own operator basis, the
"Mainz basis". Maeli's coefficients are in the Warsaw basis.
`MaeliChangeBasis` converts between the two at one scale, with the map of
Appendix A of that paper: a tree-level part (normalizations and choices of
operators) and a one-loop part, whose only source is `MzCluqe`, the
coefficient of the crossed scalar-current operator that the Mainz basis has
in place of the Warsaw tensor operator (it feeds `Clequ1` and `Clequ3`). The
map is part of the evolution package and can be used on its own, like
`MaeliEvolve`.

**Names.** A Mainz coefficient is `Mz` in front of the Warsaw-style name:
`MzCHW`, `MzCuH[3, 3]`, `MzCll[1, 2, 2, 1]`. Where the Mainz basis has a pair
of operators with parallel and crossed contractions, the crossed one has the
suffix `x`. The relations at tree level, with the SM couplings $g$, $g'$,
$g_s$, $\lambda$ and the Yukawa matrices $G_{u,d,e}$:

| Warsaw | in Mainz coefficients |
|---|---|
| `CHW`, `CHB`, `CHG`, `CHWB` | $g^2$ `MzCHW`, $g'^2$ `MzCHB`, $g_s^2$ `MzCHG`, $\tfrac12 g g'$ `MzCHWB` |
| `CW`, `CG` | $-g^3$ `MzCW`, $-g_s^3$ `MzCG` |
| `CHWtilde`, `CHBtilde`, `CHGtilde`, `CHWtildeB` | $-g^2$ `MzCHWtilde`, $-g'^2$ `MzCHBtilde`, $-g_s^2$ `MzCHGtilde`, $-\tfrac12 g g'$ `MzCHWtildeB` |
| `CWtilde`, `CGtilde` | $g^3$ `MzCWtilde`, $g_s^3$ `MzCGtilde` |
| `CuW`, `CuB`, `CuG` (same for d; for e only W and B) | $-\tfrac12 g$ `MzCuW`, $-g'$ `MzCuB`, $-g_s$ `MzCuG` |
| `CHbox`, `CHD` | `MzCHD`/2, `MzCHDx` |
| `CH` | `MzCH` + $\lambda$ `MzCHD` |
| `CuH` (same for d, e) | `MzCuH` + $\tfrac12 G_u$ `MzCHD` |
| `CHl1`, `CHl3` (same for `Hq`, `qq`, `lq`) | `MzCHl` + `MzCHlx`/2, `MzCHlx`/2 |
| `Cud1`, `Cud8` (same for `qu`, `qd`, `quqd`) | `MzCud` + `MzCudx`/3, 2 `MzCudx` |
| `Clequ1[p, r, s, t]`, `Clequ3[p, r, s, t]` | `MzClequ[p, r, s, t]` $-\tfrac12$ `MzCluqe[p, t, s, r]`, $-\tfrac18$ `MzCluqe[p, t, s, r]` |
| every other coefficient | the same with `Mz` in front |

Two traps: `MzCHD` is twice `CHbox`, and the Warsaw `CHD` is `MzCHDx`; the
indices of `MzCluqe` are in the order l, u, q, e.

**Replacement rules.** With the name of a basis as the first argument the
result is a list of rules that writes the coefficients of the OTHER basis
in that one, for use with `/.`:

```mathematica
lik = BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]];
lik["Chi2"] /. MaeliChangeBasis["Mainz", 91.1876]  (* in Mainz coordinates *)
lik["Chi2"] /. MaeliChangeBasis["Mainz", M]  (* couplings as functions of M *)
MaeliChangeBasis["Mainz"]  (* the map as formulas: couplings as symbols *)
(* the other direction: the Mainz symbols written in Warsaw symbols *)
MaeliChangeBasis["Warsaw", 3000.]
```

The scale argument decides how the SM couplings appear:

- a number (GeV): numbers, from the SM couplings of Maeli's running at that
  scale (`MaeliSMCoupling`);
- a symbol or an expression: `MaeliSMCoupling[..., M]`, which become
  numbers when `M` gets a value, and which `D` differentiates;
- no scale: the symbols `g`, `gp`, `gs`, `\[Lambda]` (the quartic),
  `Gu[i, j]`, `Gd[i, j]`, `Ge[i, j]` (DsixTools' names), with exact rational
  coefficients. A coupling
  symbol that has a value in your session is an error.

With a scale, the coefficient symbols are real coordinates, as in Maeli's
likelihoods, and each right-hand side is the real part of the map, so that a
$\chi^2$ stays a real polynomial. What is dropped is an imaginary remainder
from the CKM phase of the Yukawa matrices (for example in `CuH[1, 3]`, which
receives $\tfrac12 G_u^{13}$ `MzCHD`): "all imaginary parts zero" is not
the same condition in the two bases. Without a scale the result is the
exact complex map, with `Conjugate` written out. `"RealParameters" -> True`
or `False` chooses either form by hand.

The rules hold at one scale, which must be the scale at which the
coefficients of the expression are defined: the `"HiScale"` of a likelihood
with running; without running each observable has its own scale, so one
scale for the whole likelihood is an approximation. They act on symbolic
expressions, so on `lik["Chi2"]` where it exists, not on the numerical
functions.

**Values.** With a list of rules as the first argument, values in one basis
are converted to values in the other (the direction is read from the
names). This is the form for a matching result: values may be complex, and
may be expressions.

```mathematica
MaeliChangeBasis[{MzCHW -> 0.3, MzCHD -> 0.1, MzCHDx -> 0.2}, 3000.]
(* {CH -> 0.0167, CHbox -> 0.05, CHD -> 0.2, CHW -> 0.1204,
    CdH[1, 1] -> 6.3e-7 - 1.1e-26 I, ..., CuH[3, 3] -> 0.0405 - 5.0e-13 I} *)
MaeliChangeBasis[{CHbox -> 0.05, CHD -> 0.2}, 3000.]  (* Warsaw to Mainz values *)
```

The Yukawa coefficients come out complex: the phase of the CKM matrix gives
them imaginary parts, a few physical (`CuH[1, 3]` $\to 0.00034 + 0.00014\thinspace i$),
most at the level of rounding, which `Chop` removes (it also sets entries
below $10^{-10}$ to zero).

At a symbolic scale the result can be the `"Model"` of a likelihood when
all its entries are real:

```mathematica
rules = MaeliChangeBasis[{MzCHq[3, 3] -> Power[y, 2]/2 Power[1000/M, 2],
    MzCHqx[3, 3] -> -Power[y, 2]/2 Power[1000/M, 2]}, M];
lik = BuildLikelihood["model", GetObservables["Current", "ZandWpole_ee"],
  "Model" -> rules, "HiScale" -> M];
```

A real Mainz value can give complex Warsaw values through the phase of the
CKM matrix in the Yukawa matrices (`MzCHD` feeds `CuH[1, 3]` and the other
Yukawa coefficients), and `"Model"` refuses complex rules. Then take the
real rules from the replacement rules above, at the model's point with every
other Mainz coefficient zero (the Mainz coefficients are the keys of the
opposite list):

```mathematica
point = {MzCHD -> Power[1000/M, 2], MzCqqx[1, 1, 3, 3] -> Power[1000/M, 2]};
mz = Keys[MaeliChangeBasis["Warsaw", M]];
Complement[Keys[point], mz]  (* must be {}: see below *)
rules = DeleteCases[
  MaeliChangeBasis["Mainz", M] /. point /. Thread[mz -> 0], _ -> 0 | 0.];
```

This recipe replaces symbols, so every coefficient of `point` must be written
with the indices of an independent component, one of the 1356 names in `mz`,
and only once. A dependent name of the same coefficient, such as
`MzCqqx[3, 3, 1, 1]` for `MzCqqx[1, 1, 3, 3]`, matches nothing and would be
lost without a message; the third line finds it. (The values form above
accepts both names.)

Under the default at a scale, a symbol in a value is a real parameter. Where
the map needs the complex conjugate of a value that holds a function with a
branch cut of a bare parameter (`Log[x]`, `Sqrt[x]`), the result keeps
`Conjugate[...]` unless the sign is known:
`Assuming[x > 0, MaeliChangeBasis[...]]`.

**Options.** `"MapOrder" -> 1` (default: tree level plus one loop) or `0`
(tree level only). `"Inverse" -> "Exact"` (default) or `"FirstOrder"`, for
results in the Mainz basis from the Warsaw basis: the exact inverse of the
map, or its expansion to one loop. `"From" -> "Mainz"` or `"Warsaw"` states
the basis of a list of values. For a one-loop matching result
$C_0 + C_1/(16\pi^2)$ in the Mainz basis, strictly at one loop: convert
$C_0$ with `"MapOrder" -> 1` and $C_1$ with `"MapOrder" -> 0`, and add the
first result and $1/(16\pi^2)$ times the second, coefficient by coefficient
(use `Lookup[rules, c, 0]`: entries that are exactly zero are left out). `MaeliBasisMatrix["WarsawFromMainz", mu]`
and `MaeliBasisMatrix["MainzFromWarsaw", mu]` give the map as a real sparse
matrix on the 2499 variables of `MaeliEvolveInfo[]["Variables"]`.

**Limits.** The map is that of the paper at its parameter $\xi_{rp} = 1$,
the convention of Maeli's two-loop running. The couplings are those of
Maeli's own SM trajectory. Only the coefficients are converted: the Higgs
quartic differs between the bases by a term in `MzCHD` times the Higgs mass
parameter, which the map does not apply. Maeli does not run coefficients in
the Mainz basis, and its accessors, bounds and planes work in Warsaw
coefficients.

## Flavor symmetries

An exact flavor symmetry reduces the coefficients with flavor indices to
a smaller set of invariant parameters. Maeli finds the parameters of a
symmetry, maps every coefficient to them, and turns a likelihood into one
in the parameters. CP conservation is imposed with the symmetry: the
parameters are CP-even.

```mathematica
FlavorInvariants["U2^5"]["Parameters"]
(* 115 names (the nine without flavor indices are not listed),
   among them CHq1["ii"], CHq1[3, 3] and Cqq1["iijj"] *)
FlavorRules["U3^5", {Cee[1, 1, 1, 1], Cee[1, 1, 2, 2], CuH[3, 3]}]
(* {Cee[1,1,1,1] -> 2 Cee["pprr"], Cee[1,1,2,2] -> Cee["pprr"], CuH[3,3] -> 0} *)
lik = BuildLikelihood["LEP", GetObservables["Current", "ZandWpole_ee"]];
sym = ImposeFlavorSymmetry[lik, "U2^5"];
sym["Variables"]
BoundTable[sym, {CHq1["ii"], CHq1[3, 3], CHl3["ii"]}]
```

| Preset | Group | CP-even parameters |
|---|---|---|
| `"U3^5"` | $U(3)^5$ | 41 |
| `"U2^5"` | $U(2)^5$, third generation free | 124 |
| `"U2^2xU3^3"` | $U_q(2)\times U_u(2)\times U_d(3)\times U_\ell(3)\times U_e(3)$ | 72 |
| `"MFPcore"` | $SU(2)_q\times U(1)^{13}$ (arXiv:2512.04159) | 180 |
| `"U1^14"` | one phase per flavor, $q_3$ and $u_3$ sharing one | 211 |
| `"None"` | no symmetry | 1350 |

The counts include the 9 coefficients without a flavor index. (Copying a
preset name from the PDF, retype its `^`: some viewers copy it as another
character.)

- **Other symmetries** are lists of factors on the fields `"q"`, `"u"`,
  `"d"`, `"l"`, `"e"` and generations 1 to 3: `FlavorU[field, gens]`
  ($U(n)$; a list of fields for one group acting on all of them alike),
  `FlavorSU[field, gens]` ($SU(n)$ instead) and
  `FlavorU1[{{field, gen} -> charge, ...}]` (a $U(1)$ with exact charges). `FlavorSymmetry[name]` gives the
  factors of a preset. Invalid input is an ERROR.
- **Names.** A parameter is its operator with one string of index
  positions: a digit is a fixed generation, a letter that appears twice is
  a sum over a multiplet (`i j k l` for a pair of generations, `p r s t`
  for a triplet). An invariant that is a single component keeps its integer
  indices. Under `"U2^5"`, `CHq1["ii"]` is $C_{Hq}^{(1)}$ of the first two generations, the
  same for both. These names are reserved: written that way they are
  variables of a likelihood everywhere (accessors, bounds with a scale,
  plots, `AddPriors`, files, merges).
- **Normalization.** A parameter stands for the coefficient tensor in
  DsixTools' symmetric basis, so a universal $C_{ee}$ gives
  `Cee[1,1,1,1] = 2 Cee["pprr"]`, as DsixTools' `ToSymmetric` does.
- **`ImposeFlavorSymmetry`** is a change of variables of the stored
  likelihood: the $\chi^2$ of the result at the parameters equals that of
  the original at the mapped coefficients. Forbidden coefficients and the
  six CP-odd coefficients without a flavor index are set to zero (one NOTE
  names them); SM input shifts and the nine CP-even coefficients without a
  flavor index stay. A second symmetry on the same likelihood is an ERROR,
  and `MergeLikelihoods` needs the same symmetry on every input. A
  likelihood built with a symbolic high scale or with `"Coefficients"` is
  refused (ERROR): give `"FlavorSymmetry"` to `BuildLikelihood` instead.
- **With running**, the symmetry holds at the high scale: use
  `"FlavorSymmetry"` in `BuildLikelihood` with Maeli's own running
  (*RGE running*). After a running function of your own, the result is
  right only if that function returns every coefficient at the high scale that
  feeds the one it is asked for (none left out); Maeli cannot check that and prints one NOTE.
  To study a few parameters, fix the others at zero after imposing the
  symmetry, never by leaving coefficients out of the running.
- **The frame.** A symmetry that singles out the third generation of the
  quark doublet depends on the flavor basis. It is imposed in the frame of
  the likelihood's coefficients: without running that of the data at their
  own scales; with Maeli's running the basis of the running (down quarks
  diagonal at $M_Z$).

**Running without a likelihood.** `FlavorRules` needs no likelihood. To
write a coefficient at a low scale in the parameters of a symmetry imposed
at the high scale, put its rules into a row of `MaeliEvolve`:

```mathematica
(* CHq1[3,3] at 125 GeV as a linear function of the coefficients at 3 TeV *)
row = MaeliEvolve[CHq1[3, 3], 125., 3000.];
(* each component at 3 TeV -> its parameter of the symmetry, or 0 *)
rules = FlavorRules["U3^5", Variables[row]];
res = Chop[Expand[row /. rules]];
Variables[res]
(* all 41 parameters: CG, CH, ..., CHq1["pp"], Cqq1["pprr"], ... *)
res /. Thread[Variables[res] -> 1.]
(* 0.593 *)
```

Impose the symmetry at the high scale, as here, and not on the results of
the running at the low scale: the running breaks it through the Yukawa
couplings. `MaeliEvolveMatrix` gives many rows at once.

## Adding your own data

There is no build step: the data are plain Mathematica files under
`code/`, loaded at `Get`. Add three files and reload. They have the format
of Maeli's own data files, which may change before version 1.0.

`code/BSMtheory/<era>/<Class>/<Subclass>/<name>.m` — the SMEFT shift,
one polynomial per bin:

```mathematica
AssociateTo[BSMShiftTable, "MyObs" -> <|
  "LO" -> <|"Linear" -> {0.12 CHD - 0.03 CHWB}, "Quadratic" -> {0}|>
|>];
```

`code/Observables/<era>/<Class>/<Subclass>/<name>.m` — the observable:

```mathematica
RegisterObs["MyObs", <|
  "Label" -> "MyObs", "Class" -> "MyClass", "Subclass" -> "mysub",
  "Subclasses" -> {"mysub"}, "NBins" -> 1,
  "SMValue" -> <|"LO" -> {1.0}, "NLO" -> {1.0}, "best" -> {1.0}|>,
  "Scale" -> {125.}, "ThCorrMat" -> {{1.}},
  "BSMShift" -> Lookup[BSMShiftTable, "MyObs"],
  "Measurements" -> <|
    "MyExpt" -> <|"Central" -> {1.05}, "ExpErr" -> {0.1}, "ThErr" -> {0.02}|>
  |>
|>];
```

`code/Datasets/<era>/<Class>/<Subclass>.m` — the block:

```mathematica
If[!ValueQ[DatasetSingletons], DatasetSingletons = {}];
AppendTo[DatasetSingletons, <|
  "Era" -> "Current", "Class" -> "MyClass", "Subclass" -> "mysub",
  "Subclasses" -> {"mysub"}, "Name" -> "MyObs", "Observables" -> {"MyObs"},
  "Experiment" -> "MyExpt"
|>];
```

After `Get["Maeli/Maeli.m"]`, `GetObservables["Current", "MyClass"]` returns
the new block. Use the split form (`StatErr`, `SystErr` with
`StatCorrMat`, `SystCorrMat`) or a `CorrMat` for several bins, as
described under *Uncertainties*. The existing files are complete
examples. Correlation matrices hold correlations (unit diagonal, entries
between $-1$ and 1), checked at load and at each build. A block's
`"Name"` identifies it: two different blocks with one name in a build are
an ERROR (the same block selected twice counts once).

## License

Maeli's code and data are free software under the GNU General Public
License, version 3 or (at your option) any later version. The full text is
in the file `LICENSE`; the `README` states the one additional term (the
author attributions and citation notices must be preserved in copies and
modified versions) and that the Maeli name and logo are not covered. The
font files in `fonts/` are under the SIL Open Font License 1.1. This
guide, the other files in `docs/` and the reference pages in
`Documentation/` are licensed under Creative Commons
Attribution 4.0 International (CC BY 4.0). Notebooks, scripts and programs of
your own that only load Maeli and use its functions are not covered by the
license; you may publish them under any terms. The license puts no condition on
results obtained with Maeli; we ask that you cite it as the `README`
describes.
