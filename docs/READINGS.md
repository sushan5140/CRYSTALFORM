# The second experiment

Only this section concerns the readings command. Fix equal-line Gaussian doublets at (s, s+2) for 0 ≤ s ≤ 1 and (t−1, t−0.5) for 0 ≤ t ≤ 0.1. Both components have standard Gaussian blur and allow arbitrary probability distributions of shifts. Assume known unit total, zero background and noiseless integration on disjoint positive-width intervals inside [−2,−1], with no minimum width. The same chosen bins must distinguish every mixture with each share at least p from both refitted pure families.

M10 reports strict thresholds. A design of at most m bins succeeds if p exceeds its threshold. The following values are rounded. The package compares exact fractions against stored outward enclosures.

| Ideal bins | Boundary, approximately | Limiting edge |
|---|---|---|
| 13 | 1.8997008987170494e−10 | Left |
| 14 | 9.413798127687808e−12 | Right |
| 15 | 4.1311118864965304e−13 | Right |
| 16 | 2.4006090135216335e−14 | Right |

Only these four orders are included. A pass at 13 yields an upper bound. Failure through 16 yields a lower bound of 17. At 14–16, passing that order and failing the preceding one establishes the minimum under the M10 result. Within an unresolved enclosure the program returns boundary_uncertain. The five fixed explorer presets are well clear of these boundaries. They all refer to the same theoretical model. Tiny signal shares are not practical instrument specifications.

The optional replay recalculates both 13-bin edge candidates and the right-edge 14–16 cases. It verifies numerical certificate outputs and their exact correspondence to the package. Mathematical interpretation relies on the internally reviewed analytical arguments in M10, Thresholds and Doublet. The full derivations and the earlier 1–12 sequence are outside this software release.
