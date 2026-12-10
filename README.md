## TargetedBeast package for [BEAST 2](https://beast2.org)

[![Operator validation](https://github.com/nicfel/targetedbeast/actions/workflows/validation.yml/badge.svg)](https://github.com/nicfel/targetedbeast/actions/workflows/validation.yml)


## Install the package

### Installing through BEAUti

TargetedBeast is a [BEAST2](http://beast2.org) package. This branch requires BEAST 2 v2.8.0; for BEAST 2.7 use the 2.7 releases.
If you have not already done so, you can get BEAST 2 from [here](http://beast2.org).

To install TargetedBeast, it is easiest to start BEAUti (a program that is part of BEAST), and select the menu `File/Manage packages`. A package manager dialog pops up, that looks something like this:

![Package Manager](https://github.com/nicfel/targetedbeast/raw/main/doc/package_repos.png)

If the TargetedBeast package is listed, just click on it to select it, and hit the `Install/Upgrade` button.

If the TargetedBeast package is not listed, you may need to add a package repository by clicking the `Package repositories` button. A window pops up where you can click `Add URL` and add `https://raw.githubusercontent.com/CompEvol/CBAN/master/packages-extra-2.7.xml` in the entry. After clicking OK, the dialog should look something like this:

![Package Repositories](https://github.com/CompEvol/CCD/raw/master/doc/package_repos0.png)

Click OK and now TargetedBeast should be listed in the package manager (as in the first dialog above). Select and click Install/Upgrade to install.

### Install by hand

* Download the package from [here](https://github.com/nicfel/targetedbeast/releases/download/v.1.0.0/TargetedBeast.v1.0.0.zip)
* Create TargetedBeast directory inside BEAST package directory
  * for Windows in Users\<YourName>\BEAST\2.X\TargetedBeast
  * for Mac in /Users/<YourName>\/Library/Application Support/BEAST/2.X/TargetedBeast
  * for Linux /home/<YourName>/.beast/2.X/TargetedBeast
  Here <YourName> is the username you use, and in “2.X” the X refers to the major version of BEAST, so 2.X=2.7 for version 2.7.7.
* Unzip the file `TargetedBeast.v0.0.8.zip` inside the TargetedBeast directory

## Build from code

This branch targets BEAST 2.8 and builds with Maven. It needs JDK 25 or later and Maven 3.9 or later; BEAST itself comes
from Maven Central.

| Command | Result |
| --- | --- |
| `mvn test` | Compiles and runs the test suite (JUnit 5), including the operator validation suites |
| `mvn package -DskipTests` | Builds the package zip `target/TargetedBeast.v2.2.0.zip` |

To install the zip by hand, unzip it into a `TargetedBeast` directory inside the BEAST 2.8 package directory, as
described under "Install by hand" above (with 2.X = 2.8). The package uses only libraries that BEAST 2.8 ships, so the
zip holds one jar.

The Ant `build.xml` is the BEAST 2.7 build and does not work on this branch.

## Using TargetedBeast

## In BEAUti

* Set up your analysis as per usual
* Select the menu `View=>Show Operators` panel

![Show operators](https://github.com/nicfel/targetedbeast/raw/main/doc/show-operators.png)


* Select TargetedOperatorSchedulefrom the drop-down box under Operator schedule at the bottom of the screen.

![Select targeted schedule](https://github.com/nicfel/targetedbeast/raw/main/doc/select-targeted-schedule.png)

After saving, the operator schedule is replaced, and when running the XML in BEAST a message appears after the list of citations that looks something like this:

```
replacing YuleModelSubtreeSlide.t:dna with BactrianSubtreeSlide and RangeSlide
replacing YuleModelNarrow.t:dna with WeightBasedNodeRandomizer and HeightBasedNodeRandomizer
replacing YuleModelWide.t:dna with WeightedWideOperator and WeightedWideOperator
replacing YuleModelWilsonBalding.t:dna with TargetedWilsonBalding and TargetedWilsonBaldingusing edge lengths
replacing YuleModelBICEPSEpochTop.t:dna with IntervalScaleOperator
removing YuleModelBICEPSEpochAll.t:dna (replaced by IntervalScaleOperator)
removing YuleModelBICEPSTreeFlex.t:dna (replaced by IntervalScaleOperator)
```

## By hand

Open the XML in a text editor and search/replace `spec="OperatorSchedule"` with `spec="targetedbeast.operatorschedule.TargetedOperatorSchedule"`, save the file and run in BEAST.



With BEAST 2.8.1 or later the XML need not be edited (once the `-operatorschedule` option, CompEvol/beast3 pull request 387, is released):

```
beast -operatorschedule targetedbeast.operatorschedule.TargetedOperatorSchedule analysis.xml
```

### Operators replaced under BEAST 2.8

The BEAUti 2.8 Standard template writes different tree operators from 2.7, and the schedule follows it:

| BEAUti 2.8 operator | Replaced by |
| --- | --- |
| Narrow exchange | `WeightBasedNodeRandomizer` and `HeightBasedNodeRandomizer` |
| Wide exchange | Two `WeightedWideOperator`s, one of them targeted |
| Subtree slide (`BactrianSubtreeSlide` or `BactrianSubtreeScale`) | `BactrianSubtreeSlide` and `RangeSlide` |
| Wilson-Balding | Two `TargetedWilsonBalding`s |
| Tree scaler (`UpDownOperator` on the tree alone) | `IntervalScaleOperator` |
| Clock up-down, alone or inside an `AdaptableOperatorSampler` | `IntervalScaleOperator` on the same parameters |

The 2.7 epoch and stretch operators (`EpochFlexOperator`, `TreeStretchOperator`) are deprecated in 2.8 and no longer
written by BEAUti.

## Operator validation

Every operator/setting is verified. The suites run in CI as a pass/fail check — the badge at the top of
this README is green when detailed balance and prior invariance hold
([`.github/workflows/validation.yml`](.github/workflows/validation.yml)).

The figures below are regenerated **locally** (CI does not render or commit them) in two steps, then
committed by hand when they change:

```
mvn test                     # runs the detailed-balance + rate-prior suites -> csv/md + rateprior logs
Rscript validation/render.R  # turns those into the PNGs embedded below
```

(The rate-prior step runs ~19 MCMC chains and is slow.)

**Detailed balance** (`DetailedBalanceTest`, `CoScalerDetailedBalanceTest`): apply one operator step to
states drawn iid from a known target and check that the accept-weighted flow between state buckets is
symmetric. A wrong Hastings ratio breaks the symmetry. The summary is a matrix — one row per
operator/setting (tree moves plus the rate/stdev/mean co-scalers, including the `sqrtWeights`, Bactrian
and up/down variants), one column per bucket type (tree length, imbalance, root-child height, rate
spread, …), each cell pass / vacuous:

![Detailed-balance summary](validation/detailed_balance.png)

Forward vs. backward flow for every bucket, one panel per test (points on the `y=x` line ⇒ balanced;
grey = vacuous low-count buckets). All operators balance across every bucket:

![Detailed-balance per bucket](validation/detailed_balance_buckets.png)

**Prior invariance** (`RatePriorMCMCTest`): each operator, run as the dominant move under the pure
prior, must reproduce the DirectSimulator ground truth (grey) for the tree statistics:

![Prior invariance: tree height](validation/rateprior_tree_height.png)

## Citing

Bouckaert RR, Weidemüller PH, Esquivel Gomez LR and Müller NF.
Improving the Scalability of Bayesian Phylodynamic Inference through Efficient MCMC Proposals.
[BioRxiv](https://www.biorxiv.org/content/10.1101/2025.06.18.660471v1),
[doi:10.1101/2025.06.18.660471](https://doi.org/10.1101/2025.06.18.660471),
2025
