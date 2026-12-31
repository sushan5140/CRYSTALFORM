# How the witness works

Take equal-weight lines at 0 and 3 for A, and at 0 and 1 for B. Write B(t) for B translated by t. The identity A(0) + B(1) = B(0) + B(2) follows by listing the four positions. Multiply both sides by p, then add (1 − 2p) B(0) to both. Every coefficient stays nonnegative for 0 < p ≤ 1/2. Both sides have total one, and both have the line weights ((1−p)/2, (1−p)/2, p/2, p/2). A common blur or integration over the same bins preserves that equality.

## A falsifiable change

In examples/masking.json, reduce B's upper shift from 2.1 to 1.999. The outer A line then lies strictly beyond every possible pure B line. No positive amount of A can be hidden there. At exactly 2 the endpoint matters. The software includes singleton endpoints when it partitions the shift intervals.

In examples/third.json, A spans five units and B spans one. The signed relation now uses B at shifts 0, 2, 4 with positive coefficients and 1, 3 with negative coefficients. At share 1/3 the two recipes each put 1/6 at six positions. Test a slightly higher share to cross the boundary.

## Search behind analyze

For the A direction let μ be a probability distribution over allowed A shifts. Let σ be a signed distribution over allowed B shifts. Seek A * μ = B * σ, where * denotes convolution. Its total forces σ to have mass one. Minimise T, the sum of its positive masses. A match at share p requires pT ≤ 1. Indeed, subtract the B part of a matching mixture from the pure B rival and divide the resulting shift measure by p. The positive part has mass at most 1/p. Conversely put p times the negative part on the mixture side and p times the positive part on the rival side. Pad both sides with the same B mass 1 − pT. Only nonnegative weights appear in the physical recipes.

The supports of σ can be clipped using the extreme offsets. At either extreme, only the extreme B offset can contribute in a sufficiently small neighbourhood of the extreme sum. Thus the lowest and highest support points add even for the signed law. Intersect these bounds with the allowed B interval.

Integer offsets preserve the fractional part of a shift. Partition [0,1) at all shift endpoint residues, retaining singleton boundaries. Within each open cell the admissible integer parts are constant. Integrating the equality over every integer translate of the cell produces finite vector equations. In at least one cell with positive A mass, normalising to unit A mass gives a cost no higher than the original total. Conversely, every such solution can be placed at a single residue in that cell. The program checks one representative per distinct pair of integer ranges.

Each finite system uses nonnegative columns for μ and for both signs of σ. The normalising row fixes μ mass. A feasible minimum occurs at an independent column support since bounded positive mass also bounds negative mass. Opposite signs at one shift can be cancelled. The solver enumerates supports and uses rational elimination. Early termination at cost one is exact. Time grows combinatorially, so oversized searches return unknown. The verifier performs a separate direct expansion of both nonnegative recipes.

This implementation follows the local lattice construction in CRYSTALFORM M10, Multiplets §7. It omits the unconstrained compact-representation classification. It makes no uniqueness claim about sampled, noisy or experimentally observed data.
