# How to check the two inference results

[Findings](FRONTIER.md) · [Code](../src/plastic_degradation/frontier) · [Inputs](../data/frontier/README.md) · [Result tables](../results/frontier/README.md)

## 1. One ranking across many experimental settings

**Question.** If every enzyme must receive one strict position regardless of setting, how many observed pairwise comparisons must the ranking get wrong? The optimum uses the outcomes themselves. It sets a limit on any such ordering of these examples. The limit need not carry to another distribution of proteins or conditions.

### Inputs and abstention

In the [design workbook](../data/pet/norton_baker.xlsx), take the 81 complete TfCut2 EVdesign profiles in round 5 and the [three earlier cohorts](DISCOVERY_METHODS.md) separately. Exclude any earlier sequence present in the final cohort, including its one incomplete design. Check that the 191 retained sequence hashes occur only once. Use the two temperatures, four pH values and two materials with paired duplicate wells. For each pair and setting, compare sums of the two wells in integer hundredths to avoid numerical tie breaking. In the envelope analysis cast a vote only when both wells on one side exceed both wells on the other. Equality always abstains.

In [Erickson D6](../data/pet/erickson.xlsx), use 18 enzymes after excluding 204, five temperatures, six buffer settings and three PET forms. For each capped entry treat 500 as a lower bound without a finite upper bound. Abstain when the order is unresolved. Repeat with every uncapped measurement widened by its reported SD in both directions, truncating the lower end at zero. Intervals here are stress tests. Neither an SD nor a range of duplicates is a confidence interval.

Never compare two raw readings taken in different settings or studies. Each pair and setting gets one vote at most. As a result, settings with many ties have less weight. Count comparisons, not independent samples.

### Largest subset that a common order gets completely right

Reduce the votes on each unordered pair to one of four states. A pair may have no strict comparisons, go both ways, or favor one of the two designs exclusively. A feasible subset must have one consistent direction for every pair and all these directions must fit a total order. In [the enumeration](../src/plastic_degradation/frontier/subsets.py), visit members by increasing source index to encounter each set once. Intersect the remaining candidates with the neighbors having a consistent direction to the new member. For each new member, the preceding members it loses to must form a prefix of the current order. This insertion condition is necessary and sufficient because every pair has one direction. Prune only when even adding all remaining candidates cannot reach the best size. Retain equal maxima to count every maximizing set. Tests independently enumerate permutations for all 64 possible three-member vote patterns.

For complete point measurements, one profile precedes another exactly when it weakly exceeds the other in every coordinate and strictly exceeds it in at least one. Sorting profiles lexicographically puts all strictly dominated profiles earlier. Set the level of each profile to one plus the maximum level among those it dominates, with empty maximum zero. Each level is an antichain. A chain uses at most one member per level, and following maximizing predecessors constructs a chain that attains the number of levels. This is an application of [Mirsky's theorem](https://doi.org/10.1080/00029890.1971.11992886). We verify that every same-level pair is either tied everywhere or has opposing votes. With intervals or censoring we make no transitivity assumption and use the enumeration alone.

### Witnesses for the exact limit

This is a [Kemeny-type ordering problem](https://doi.org/10.1016/j.tcs.2009.08.033) with abstentions. Let `v[i,j]` count settings in which item i strictly exceeds item j in a group. Allocate one real ordering to every group of settings that share the revealed factors. Pooled means a single group. Full context means a different group for every setting.

For a strict order let `x[i,j]` be one if i precedes j, defined for i below j in index order. The score is the sum of the entries below the diagonal of v plus

    sum over i < j of (v[i,j] - v[j,i]) * x[i,j].

Independently choosing each pair's majority gives an easy upper bound, but those choices can cycle. Every total order obeys the triangle inequalities

    0 <= x[i,j] + x[j,k] - x[i,k] <= 1    for i < j < k.

[The optimizer](../scripts/prove_pet_orders.py) separates violated triangles, solves binary subproblems, and obtains prices from their linear relaxations. Solver output alone is insufficient for a reported optimum. The [proof file](../data/frontier/order_proofs.json) stores a permutation, signed integer prices, a positive scale and a digest of both item order and votes for every group. Indices follow the sorted sequence hashes for the designs and sorted enzyme labels for D6.

[The independent verifier](../src/plastic_degradation/frontier/orders.py) first counts satisfied votes directly from the permutation. For each signed price u, subtract u times its triangle expression from the scaled objective and add max(0,u) to the constant. The resulting objective bounds every valid order from above. Maximize it by choosing each pair independently, divide by the scale and round down. All calculations after vote construction use integer counts and prices. Accept only if the upper bound equals the achieved score. A nonzero gap fails the analysis. The implementation checks 696 optima, comprising 4 × 2 × 45 design groups and 2 × 168 D6 groups. Different optimal permutations or prices can give the same verified ceiling.

### Contribution and checks against arbitrary partitions

For each of the eight subsets S of the three factors, let f(S) be the sum of the optimal within-group counts. A [Shapley allocation](https://doi.org/10.1515/9781400829156-012) averages each increment f(S plus a) − f(S) over the six factor orders. Divide by the total votes minus f(empty) to get the share. This total is recovered because a single setting admits an order consistent with all of its strict interval comparisons. The allocation describes the available grid. Medium means pH in the design study and the buffer–pH combination in D6.

For each factor by itself, permute its labels independently within each combination of the other two. A label shuffle moves a whole setting's comparison matrix together. For binary factors in the 16-setting panels, hold one assignment fixed to remove a global swap. Enumerate the remaining 128 partitions, including the original. Elsewhere draw 4,096 assignments with NumPy seed 323 per factor and panel. Compare the *achieved* optimum for the true grouping to a generous *pairwise upper bound* for each shuffled grouping. When a bound falls below the optimum the alternative cannot win. A higher bound does not prove that the alternative wins. This is a negative control without a claim that labels were experimentally exchangeable.

For the duplicate check, rank the first well within each setting, average midranks over the visible group, and compare the resulting order to strict comparisons in the second well. Reverse roles. Average the two directional agreement rates, with half credit for predictive ties. A group with no outcome comparisons contributes zero to both totals. This exercise tests repeatability on the same proteins. The 58 retests in [the earlier study](STUDY.md) answer a separate later-round question.

## 2. What a material reversal reveals about an unmeasured intermediate

Treat film and powder as independent measurement axes. A step reverses if one increases strictly while the other decreases strictly. The term refers to a direction change *between materials*, without asserting genetic sign epistasis within a material.

Each measured pair P,J is the diagonal of a two-block square with intermediate arms CC and IG. The additive interaction contrast on each material is J − CC − IG + P in the reported activity units. Two unknowns per material remain. [All 16 masks](../results/frontier/observability.csv) use a block-diagonal two-material design matrix with columns for intercept, each block and their product. A contrast is identifiable iff adding it as a row does not increase rank. Both intermediates on a material are required for its interaction and all four readings for the difference of interactions. This calculation uses the saturated linear parameterization. No additive assumption is imposed on the measured data.

For opposing P,J, setting both intermediate vectors to (P+J)/2 yields four reversing steps. Assigning the coordinatewise minimum to one arm and maximum to the other yields none. Both constructions give zero interaction. This shows why a positive block-level mechanism cannot be inferred even under additivity. The [double-mutant cycle](https://doi.org/10.1016/S1359-0278%2896%2900056-9) and [rank constraints](https://doi.org/10.7554/eLife.51004) have extensive precedent. Here each factor is a coupled block and the target is a material reversal in measured activity.

### A sharp test for a two-step path

Consider P → M → J with strictly opposing endpoint changes. For each axis take L as the upper edge of the lower endpoint's interval, and H as the lower edge of the higher endpoint's interval. For a point each interval has zero width. Require L < H on both axes. Unknown values range independently over nonnegative real numbers. Closed duplicate ranges are allowed to vary independently, including across materials.

1. If the entire measured interval for M lies strictly inside (L,H) on one axis, both steps on that axis follow its endpoint direction. At least one step on the other axis must follow the opposite net change. A reversal is guaranteed but which step reversed may still be unknown.
2. If the interval can reach L or below, choose the hidden axis at its low endpoint. If it can reach H or above, choose the hidden axis at its high endpoint. With appropriate allowed endpoint values these completions can avoid any reversal. Hence strict interior is necessary for a one-axis guarantee.
3. If both axes are available, a no-reversal path is possible exactly when M can be low on both axes or high on both axes. To see this, a path with no reversal and opposing endpoints must be nondecreasing on both axes then nonincreasing on both, or the reverse. Equalities can be assigned either compatible direction. Independence permits these choices precisely when both lower bounds of M are at or below their respective L, or both upper bounds are at or above H. Exclude both possibilities to certify existence.

At points, a failed full test establishes no reversal. For intervals it means a no-reversal completion exists. A positive interval guarantee can hold even when neither particular step is individually certain across the entire box.

For the [margin check](../results/frontier/margin_sensitivity.csv), require both step magnitudes of a reversing step to exceed their axis-specific tolerance δ. Use δ equal to 0, 1, 5, 10 or 20 percent of (L+H)/2 on each axis. Retain only gaps wider than 2δ and use (L+δ, H−δ). The same proof works because at least one step must then exceed δ in the net direction. These values are sensitivity parameters with no calibrated detection-limit interpretation. [Tests](../tests/test_frontier.py) exhaust finite point and interval examples, including boundary ties.

### Validation without fabricating a measured corner

The CC and IG arms never serve as observed validation examples. Instead, take two backgrounds each measured with and without the *entire* joint block. Those four real endpoints complete a different square. Start with eight designed backgrounds whose four starting positions agree. PF05 overlaps the change at position 204 and is excluded here. Retain wild-type comparisons separately. Per temperature there are 28 background pairs × 4 pH values × 2 diagonals × 2 alternative intermediates = 448 paths. For D6 use temperature and buffer as the two changes on a single enzyme. Drop any rectangle containing a cap on either material in the comparison. There are 2,280 retained rectangles per comparison of film versus a powder. Overlapping paths reuse measurements and must not enter a binomial precision calculation.

The first material is chosen by maximizing (H−L)/(H+L), breaking ties toward film. Observe the other material if the first is insufficient. Report one or two material readings per eligible path, with endpoints treated as known. A reading represents a whole material summary, which can require multiple wells. The masked exercise uses data already collected. It cannot estimate the expense of obtaining the endpoint screens that identified the eligible questions.

For simultaneous questions, pool the set of known endpoints from *eligible* paths. Remove any intermediate already in that set. For each remaining intermediate intersect all of its requested open gaps separately by material. A single reading answers all questions **iff** its interval falls strictly inside the common gap. Otherwise some question admits both a reversal and a no-reversal completion when the other axis is hidden. The common-gap rule compares relative widths of the intersections, taking empty gaps as zero. A retrospective lower bound chooses the favorable axis with both answers in view. This is an information bound on how many distinct summaries suffice, not a realizable rule for selecting them in advance. The calculation treats each material pair, view and reported cohort separately.
