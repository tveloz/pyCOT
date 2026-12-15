# Audit of the reimplementation of Centler et al. (2008)

Date: 2026-12-14. Object of the audit: `benchmarks/centler_constructive.py`, used as
the competitor in `compare_centler.py` (Table 2 and the stage tests of
`main_bioinf.tex`, Section 3.3).

The audit was triggered by one network. `central_ecoli` appears in Table 2 with
">300 s" for the constructive algorithm, whereas Centler et al. (2008, Table 1) report
its 4 organizations in 2 s.

## Sources

- **Algorithm.** F. Centler, *Chemical Organizations in Natural Reaction Networks*,
  PhD thesis, Jena, 2008. Local copy:
  `Canada/PHD/Internship/jena2012/Computing-Decomposition/bibliography/thesis_Centler_final_online.pdf`.
  - Definitions: Sections 2.1–2.2.
  - Pseudocode: Figures 3.1–3.5.
  - Benchmark: Table 3.1.
- **Paper.** Centler, Kaleta, Speroni di Fenizio & Dittrich, Bioinformatics
  24:1611 (2008).
  - Main text and Table 1, read online.
  - Supplementary Material, OUP zip: the text in `File002.pdf`, the networks and
    their organizations in `File004.gz`.

## Findings

**F1. The network is Centler et al.'s own benchmark.**
- `data/biochemical_databases/biomodels_interesting/central_ecoli.xml` is
  byte-identical to `supplement-data/benchmark-networks/networks/central_ecoli.xml` of
  the 2008 supplement. It is the "Central E. coli" model (92 species, 168 reactions)
  of their Table 1.
- The model is the central sugar metabolism of *E. coli* with gene regulation, by
  Puchałka & Kierzek (2004), analysed by Centler et al. (2007). This file is the
  variant without sugar inflow; the `Centler2006_EcoliSugar` variants add one sugar
  inflow each.

**F2. The reimplementation is correct with respect to its own specification.**
`centler_validate.csv` (929 networks) shows that every completed check agrees with
the brute force: `full_ok`, `conn_ok`, `via_ok` and `paper_conn_ok`. There is no
correctness bug in the code.

**F3. It uses a different semi-self-maintenance convention.**
- Centler et al. use net stoichiometry. The thesis (Section 2.1.3) and the 2008 main
  text agree: s is consumed (produced) if it occurs more times among the reactants
  (products) than among the products (reactants). A catalyst is therefore neither
  consumed nor produced, and the producer sets are the educt sets of the reactions
  with a positive net coefficient (Figure 3.4).
- `centler_constructive.py` uses the convention of the paper: consumed means
  reactant, produced means product, so a catalyst counts as produced. This is stated
  in its docstring.
- Consequences:
  - The two conventions give the same organizations. Self-maintenance implies net
    semi-self-maintenance, which implies set semi-self-maintenance, and closure does
    not depend on the convention.
  - The semi-organizations differ. On central_ecoli there are 30 under the net
    convention and 88 under the set convention.
  - The paper's `defi:so` and supplement Table S1 attribute semi-self-maintenance to
    Dittrich & Speroni di Fenizio (2007). The paper's version is a relaxation of
    theirs, and the text should say so.

**F4. The competitor is the slower of Centler's two procedures.**
- Centler et al. obtain all organizations in two ways:
  - *Direct* (Figs. 3.1–3.4): all semi-organizations, then the LP. Their published
    "Organizations" columns come from this route. Thesis Table 3.1 lists "30/4
    semi-org./org." for Central E. coli, and the 30 includes disconnected sets that
    the basis route never enumerates.
  - *Basis* (thesis §2.2.2, supplement §1.3): the connected organizations of the
    network and of the network without inflow, then the unions.
- `compare_centler.py` times only the basis route, up to its basis.
- On central_ecoli, the basis route does not finish within 300 s, whether in the
  repo's code or in the faithful code of this folder, under either convention. The
  connected semi-organizations of the network without inflow explode.
- The direct route finishes in 0.07–0.3 s and gives the published counts.
- On the correctness corpus (`centler_validate.csv`):
  - the direct route completes on 788 networks and the basis route on 654;
  - where both complete, the basis route is a median 13× slower.

**F5. The paper describes the basis inaccurately.**
- In the thesis (§2.2.2) and the 2008 supplement (§1.3), the basis consists of
  connected **organizations**, O_init ∪ O_withoutinput.
- `centler_basis` returns connected **semi-organizations**, and the paper describes
  them as such: §2.3 "Its basis consists of the semi-organizations…" and the
  abstract.
- The enumeration cost is the same, since the connected semi-organizations are
  enumerated in either case. But the "basis" counts in Table 2 are not Centler's
  basis.

**F6. Efficiency detail.** In the thesis, `processedSets` is global and pruned by size
(Figs. 3.1, 3.3). In `centler_sos` the set `seen` is local to each call of
`above_containing`, so some closures are recomputed. This makes the reimplementation
somewhat slower than the original; the effect has not been quantified.

## Validation of a faithful reimplementation

`centler_faithful.py` implements Figs. 3.1–3.5 and §2.2.2 literally: net
stoichiometry, a global `processedSets`, and connected organizations as the basis.
`validate_table31.py` runs it on the networks of the 2008 supplement, converted with
`data_tools/biomodels_sbml_to_txt.py` into `centler2008_networks/`.

| network | published SO / org | ours | published connected SO / org | ours |
|---|---|---|---|---|
| Dry Mars day | 6 / 6 | 6 / 6 | 3 / 3 | 3 / 3 |
| Dry Mars night | 22 / 22 | 22 / 22 | 7 / 7 | 7 / 7 |
| Mars day | 1,496 / 1,484 | 1,496 / 1,484 | 14 / 8 | 14 / 8 |
| Mars night | 1,089,330 / 1,088,640 | not run (9.2 days in 2008) | 41 / 27 | 41 / 27 |
| Lambda | 7 / 7 | 7 / 7 | 2 / 2 | 2 / 2 |
| Central E. coli | 30 / 4 | 30 / 4 | 4 / 1 | 4 / 1 |

Every count reproduces. For Central E. coli the organizations are also identical to
the supplement's file `central_ecoli_org.xml`: four sets of 63, 64, 64 and 65
species. The smallest is E∅. The others add the non-reactive species S88, S89 or
both, which the paper's reactivity condition excludes, so the paper's engine finds
only E∅. The thesis reports 839 invocations; the faithful code performs 840 closures,
the extra one being the initial closure.

## Effect on the stage-1 comparison (corpus (ii), 16 networks)

`direct_stage1.py` times the direct route with the repo's optimized code
(`centler_sos`, connected=False, set convention, 300 s budget). It ran one network
per process with 4 processes in parallel, and a single run per network. The basis
times and ours come from `compare_centler.csv`.

| Competitor time | Ours faster | sign test p | median ratio |
|---|---|---|---|
| basis route (as in the paper) | 15/16 | 0.00052 | 18.9 |
| direct route | 15/16 | 0.00052 | 981 |
| faster of the two, per network | 14/16 | 0.0042 | 11.6 |

The stage remains decided in our favour against the best per-network choice of
Centler's procedures. Individual rows change:
- central_ecoli: direct 67 ms against ours 4.9 ms; it is no longer ">300 s";
- BIOMD608: Centler direct 0.7 ms against ours 1.3 ms;
- BIOMD594: Centler basis 2.3 ms against ours 5.4 ms;
- the direct route does not complete within 300 s on BIOMD943, BIOMD105 and
  e_coli_core.

These timings are preliminary (parallel runs, single repetition). They should be
redone with `compare_centler.py`'s protocol (sequential runs, best of `REPEATS` for
runs under 1 s).

## Genome-scale reconstructions

`direct_genome.py` runs the direct route (`centler_sos`, connected=False, 300 s) on
the two BiGG reconstructions. Neither completes:

| network | complete | seconds | closed semi-self-maintaining sets found |
|---|---|---|---|
| iAF1260 | no | 300.2 | 177,112 |
| iML1515 | no | 300.3 | 212,127 |

The basis route does not complete on them either (`ecoli_genome_check.csv`). The
statement of the paper stands, now for both procedures.

## Actions taken

- F6: `centler_constructive.py` now keeps `processedSets` global, in buckets by size,
  and drops the buckets of sizes at most that of the set just processed, as in the
  thesis. On 144 runs (60 random corpus networks of at most 80 reactions and the
  stage-1 networks, connected True/False, 20 s budget) the output is identical to
  the previous version; the total time fell from 203.5 s to 183.4 s.
- F4: `compare_centler.py` times both procedures and uses the faster one per
  network (`t_centler_best`, `centler_best_route`). The earlier results, basis
  route only, are kept as `compare_centler_basisonly.csv`,
  `compare_centler_stages_basisonly.csv` and `ecoli_genome_check_basisonly.csv`.
- F1, F3, F5: the main text and the supplement now name Central E. coli and its
  source, state the relaxed semi-self-maintenance with a proof that the
  organizations are unchanged (Lemma S2), describe both procedures and the basis as
  connected organizations, and report this validation (Supplementary Section S4,
  Table S3).

## Final staged comparison (`compare_centler.py`, both procedures, sequential protocol)

| stage | reactions | networks | decided | ours faster | Centler faster | sign test p | median ratio | clear |
|---|---|---|---|---|---|---|---|---|
| 0 | 5-80 | 30 | 5 | 2 | 3 | 1.0 | -1.3 | no |
| 1 | 81-250 | 16 | 16 | 13 | 3 | 0.021 | 6.5 | no |
| 2 | 251-500 | 2 (1 unreadable) | 1 | 0 | 1 | 1.0 | -1.7 | no |
| 3 | 501-1000 | 10 | 10 | 10 | 0 | 0.002 | inf | yes |

The preliminary stage-1 figures above (14/16, p = 0.0042) came from parallel runs;
under the sequential protocol the direct procedure also beats ours on BIOMD407, so
stage 1 is not decided at 0.01. The comparison is decided at stage 3, where
neither procedure completes in 300 s on any network and ours takes at most 3.3 s.
On iAF1260 and iML1515 neither procedure completes either. The paper (abstract,
Section 3.3, Table 2) reports this outcome.
