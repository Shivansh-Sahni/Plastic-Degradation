# What the 78 coordinate checks establish

[Study brief](FRONTIER.md) · [Reference distances](../data/frontier/reference_geometry.csv) · [Coordinate readbacks](../data/frontier/geometry.csv) · [Distributions](../results/frontier/geometry_summary.csv) · [Topology sensitivity](../results/frontier/topology_sensitivity.csv)

All generated structures in this study are **restrained comparative poses**. The check asks whether a short local relaxation of a fixed starting backbone gives a gross geometrical contradiction under specified assumptions. Starting near a known fold and holding its backbone close makes a familiar active-site arrangement likely. Neither successful relaxation nor retention of that arrangement validates a protein as a functional enzyme.

## What was computed

The fixed set contains 18 published endpoints, 18 corresponding unmeasured intermediates, the two wild-type-background assay controls, and the template's own sequence. Each of the 39 chains was examined with the modeled sulfurs free and with the designated pairs constrained by explicit covalent topology. A free calculation has zero modeled bridges. The paired calculation imposes the native pair at 241 and 259 and, where both introduced cysteines exist, the additional pair at 204 and 253. The extra cysteine at 107 in PF03 is left unpaired. These conventions do not predict oxidation state, bridge formation or all possible pairings.

[5ZOA](https://www.rcsb.org/structure/5ZOA) provides a continuous chain A over the 261 numbered positions. The template differs from the assay reference at 18 and 136. Its deposited sulfur separation at 241 and 259 is 3.855 Å. Compare [4CG1](https://www.rcsb.org/structure/4CG1) and [4CG2](https://www.rcsb.org/structure/4CG2), where it is 2.052 and 2.062 Å. The 77 models in [4CG3](https://www.rcsb.org/structure/4CG3) span 2.040–2.065 Å for this separation, 2.517–3.835 Å for the Ser–His contact and 2.343–3.051 Å for His–Asp. The 77 models describe one deposition. Treating these as 77 independent experiments would understate uncertainty.

The [fixed-input builder](../scripts/prepare_pet_coordinates.py) and [relaxation script](../scripts/check_pet_geometry.py) verify file and sequence hashes. Side chains and hydrogens were completed after removing heterogens. The histidine at 208 was assigned the neutral HID state. Local minimization used Amber14 with OBC2 implicit solvent, a nonperiodic 1.2 nm cutoff, hydrogen bond-length constraints and harmonic Cα restraints of 1,000 kJ mol⁻¹ nm⁻². The maximum iteration count was 350, with a force tolerance of 10 kJ mol⁻¹ nm⁻¹. A finite non-increasing energy was required. This does not certify convergence to the requested tolerance. Energies across sequences were never treated as comparable. No time integration was used.

## Readback and sensitivity

[Independent parsing](../scripts/audit_pet_coordinates.py) checks 261 residues in every saved model against the intended sequence and recomputes the key distances after PDB rounding. Ser–His uses Ser130 Oγ and His208 Nε2. His–Asp uses His208 Nδ1 and the nearer Asp176 carboxyl oxygen. The largest distance disagreement on readback was below 0.001 Å. No nonadjacent heavy-atom pair fell below 1.8 Å. This severe-overlap screen omits adjacent residues. It is much less sensitive than an all-atom stereochemical audit. Exposure uses a 1.4 Å probe and 256 surface points per heavy atom, with hydrogens omitted.

| Diagnostic on the 18 proposed strings | Free sulfurs | Paired topology |
|---|---:|---:|
| Cα RMS shift from template, Å | 0.174–0.221 | 0.176–0.222 |
| Ser–His, Å | 2.869–2.971 | 2.879–2.943 |
| His–Asp, Å | 2.775–2.800 | 2.770–2.798 |
| Sulfur separation at 241 and 259, Å | 4.757–4.888 | 2.029–2.043 |
| Introduced sulfur separation, Å, nine CC cases | 3.545–4.948 | 2.042–2.046 |

The sulfur distances change substantially when connectivity is imposed. The Ser–His and His–Asp contacts vary less than the range across the deposited ensemble. The simplest explanation for the narrow spread is shared initialization with restraints. No claim of increased stability, improved binding, catalytic competence or resistance to processing follows.

**Scope.** Missing checks include independent folds, alternative templates for each new chain, conformational ensembles, polymer-interface adsorption, ligand complexes, reaction barriers and experimental measurements. No predicted free energy, rate or activity is reported. [Rebuild instructions](../data/frontier/README.md) list pinned sources and environments.
