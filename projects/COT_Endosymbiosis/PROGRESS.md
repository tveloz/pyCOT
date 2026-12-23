# Progress log — COT_Endosymbiosis

## 2026-12-10 REWORK on the irreducible-SO engine (read this first)
The project now runs on the gen_v2 engine of COT_Fundamental_Generators_Exploration
(irreducible semi-organizations, paper_irreducible_orgs/). Everything below this
section describes the earlier version (ESO pipeline); its scripts import the
missing COT_Fundamental_Generators_Legacy folder and no longer run.

- scripts/run_endosymbiosis.py  MAIN ENTRY. Comment/uncomment (host, symbiont,
  scenario) in RUNS; outputs/runs/<case>/ gets structures.png (three Hasse
  diagrams), composition.png, host/symbiont/merged.html, csv, json, log.
- scripts/endosymbiosis_irreducibles.py  pipeline (food, engulfment merger,
  engine, classification host/symbiont/juxtaposed/interdependent/novel,
  autonomy of partner irreducibles, E0 gain).
- scripts/endosymbiosis_figures.py  pictures.
- scripts/cases.py  validation cases (toy, mito_ecoli) + first genome-scale batch.
- Models: data/ModelSEED/paracoccus_Pd1222.txt (KBase table, converter
  real_data/convert_modelseed_table.py); data/Archaea/iVS941.txt
  (M. acetivorans, converter real_data/convert_methanosarcina_tables.py, 7
  source typos fixed); hosts iAF692, iRC1080, symbiont iJN678 from BiGG.
  Missing: S. solfataricus iTU515 (user asking the authors).
- Food: replenished (inflow) / non-replenished (initial only). Classical COT
  reading by default; restricting to clos(F) alone empties the lattice of a GEM.
- Food scenarios are PROVISIONAL, to be replaced by Daniela's.


Read this first if resuming after a context reset. See `THEORY.md` for the
conceptual framework this implements.

## Task (from user, verbatim intent)
1. Identify non-standard inflows that guarantee interesting (large) EPMs —
   generalize the E. coli trace-metal fusion finding into a searchable tool.
2. Link this to endosymbiosis: two entities in a medium, one engulfs another,
   changes its inflow; the combined network shows extraordinary EPM size
   growth reflecting complexification. May include reactions that only become
   possible when combined (structural synergy) — requires biochemical
   judgement beyond the raw models.
3. Propose this as a modelling framework for endosymbiotic evolutionary
   transitions.
4. Toy model first, then real BioModels/BiGG data. Write a report.
5. User is away ~10 hours. Check progress every ~1 hour (ScheduleWakeup) so as
   not to silently stall — this has happened before in this session (MiKTeX
   installer hang went undetected for a long time).

## Status: toy model + fusigenic-inflow tool both VALIDATED (on toy AND real
e_coli_core data). Moving to real-data endosymbiosis mergers next.

## IMPORTANT scalability constraint (read before running big sweeps)
`fusigenic_inflow_search.py`'s exhaustive per-species sweep re-runs the FULL
ERC→hierarchy→synergy→complementarity→EPM pipeline once per candidate. That's
~0.05-0.1s/candidate on e_coli_core (fine, exhaustive over ~65 candidates in
~5s) but the pre-EPM stages alone take ~50s on iAF1260-scale networks (1500+
ERCs) -- confirmed earlier this session. An exhaustive sweep over ~1400
candidate species at iAF1260 scale would take on the order of 50000s (~14h)
and is NOT feasible. For genome-scale networks: ALWAYS pass a curated
candidate list (e.g. just the known trace metals) or `--max-candidates` with
a small number (20-30), never run the bare exhaustive default.

## Log
- [t0] Created project skeleton (`toy_model/`, `real_data/`, `scripts/`,
  `outputs/`, `report/`, `figures/`), wrote `THEORY.md`.
- [t0] Found existing `projects/COT_Fundamental_Generators_Complex/` with a
  108-organism BiGG catalogue (`network_catalogue_bigg_organisms.csv`) — will
  reuse for the real-data phase rather than re-curating.
- [t1] Built `scripts/merge_networks.py` (compartmentalised union: relabels
  ALL symbiont species AND reaction names with a tag, e.g. `__endo`, to avoid
  namespace/name collisions — read_txt raises on duplicate reaction names, so
  this isn't optional). Fixed two bugs: (a) used `%` comments initially, but
  `pyCOT.io.functions.read_txt` only recognises `#`; (b) forgot to relabel
  reaction NAMES not just species, causing duplicate-reaction-name errors on
  the two networks' identically-named `INFLOW_*` reactions.
- [t1] Built toy model (`toy_model/host_alone.txt`,
  `symbiont_alone.txt`): host = lumped glycolysis + fermentation (real
  biology: NAD+ regeneration via fermentation is the primitive host's only
  option without a partner), symbiont = lumped glycolysis + pyruvate
  oxidation + ETC/oxidative-phosphorylation + Fe-S cluster biogenesis (ISC
  pathway — real, well-documented mitochondria-exclusive eukaryotic
  function, used deliberately as the host's genuine, non-optional
  dependency: host's `BIOSYN` reaction needs `fescluster_h`, which the host
  has NO way to produce alone).
- [t1] Built `scripts/endosymbiosis_analysis.py` (before/after EPM
  comparison + hybrid-EPM classification by species-name suffix).
- [t1] **Toy model VALIDATED, hand-checked against direct closure
  computation before running the code (see chat scratch reasoning, not
  persisted — result matched exactly):**
  - Host alone: 1 EPM, size 8.
  - Symbiont alone: 1 EPM, size 12.
  - Merged (host + relabelled symbiont + 3 interface reactions: pyruvate
    host→symbiont, ATP symbiont→host, Fe-S cluster symbiont→host): 1 EPM,
    size 22 — and it is the ONLY EPM, 100% hybrid (draws on both host- and
    symbiont-tagged species). Gain of +2 species (`fescluster_h`,
    `macromol_h`) beyond the naive 8+12=20 union — these two species are
    reachable ONLY because of the interface, the clean "hybrid" signature
    THEORY.md predicted. Fusion (2 EPMs → 1) AND growth (max size 12 → 22)
    both present simultaneously, matching the E. coli cofactor-fusion
    pattern qualitatively, at a toy scale.
  - Files: `toy_model/host_alone.txt`, `symbiont_alone.txt`, `merged.txt`
    (generated by `merge_networks.py`, not hand-written).
- [t1] Built `scripts/fusigenic_inflow_search.py` (Question 1). Caught and
  fixed a scoring bug: original `fusion_score = -Delta_count * Delta_mean`
  zeroed the score whenever Delta_count == 0 exactly (multiplying by 0),
  even when mean size grew a lot -- caught by hand-checking on the toy host
  network, where `fescluster_h` (the correct top candidate, ground-truth
  known from the toy model's own design) was scored 0. Fixed to
  `Delta_mean * (1 + max(0, -Delta_count))`.
- [t1] Validated on toy host: top candidate = `fescluster_h` (score 2.0,
  Delta_mean=+2.0), exactly the species the toy model was designed so the
  host cannot produce alone -- Question 1's generic search independently
  rediscovers Question 2's endosymbiotic dependency without being told about
  it. Worth foregrounding in the report as a consistency check between the
  two frameworks.
- [t1] Validated on REAL data (e_coli_core, aerobic core food, exhaustive
  sweep over all 65 non-food species, ~5s total): top fusigenic candidates
  are pathway-INTERMEDIATE shortcuts (2pg_c/3pg_c/pep_c: Delta_count=-4,
  Delta_mean=+8.2; TCA intermediates acon_C_c/cit_c/icit_c: Delta_count=-3,
  Delta_mean=+5.8), NOT trace metals -- because e_coli_core is a reduced
  "core" model that barely represents cofactor biosynthesis machinery at
  all (unlike iAF1260/iJO1366/iML1515, which is where the companion paper's
  trace-metal fusion finding came from). This is a real, interesting
  finding in its own right: fusigenic inflows are reconstruction-detail-
  dependent, and "shortcut a pathway you'd otherwise have to build from
  scratch" is a DIFFERENT, apparently more powerful, fusion mechanism than
  "supply a missing cofactor" -- both are real, at different points in a
  network's structure. Full ranked table in
  `outputs/ecoli_core_fusigenic_search.log` [TODO: copy the background
  task's log there, currently only in the OS temp dir at
  /c/Users/hp/AppData/Local/Temp/ecoli_fusigenic.log].
- [t2] iAF1260 targeted trace-metal fusigenic search still running in
  background (task id may have changed after context handling -- if you
  don't have the id, just re-launch: it's cheap, ~15 candidates x ~50-90s).
  Command is preserved in shell history / can be reconstructed from
  `fusigenic_inflow_search.py`'s CLI with `--candidates
  mobd_e,tungs_e,ni2_e,cbl1_e,cobalt2_e,fe2_e,fe3_e,cu2_e,mn2_e,mg2_e,
  zn2_e,ca2_e,k_e,na1_e,so4_e` on `bigg_iAF1260.txt` with the standard
  7-species aerobic core food.
- [t2] **Real mitochondrial-type merger DONE, dramatic real result.** Built
  `real_data/build_mitochondrial_case.py`: host = e_coli_core with its 3
  named oxidative-phosphorylation reactions deleted (ATPS4r fwd+rev, CYTBD,
  NADH16 -- identified by their own BiGG annotation, a real "fermentative
  lineage" stand-in built by deletion from a real curated model); symbiont =
  full unmodified e_coli_core (same reconstruction, stated explicitly in the
  script docstring as a structural stand-in for "a free-living aerobic
  respirer", NOT a literal alphaproteobacterium -- none in the local BiGG
  catalogue). Both get the standard 7-species aerobic core food (same
  convention as the companion paper). Interface: 2 reactions only
  (`XPORT_PYR: pyr_c -> pyr_c__endo`, `XPORT_ATP: atp_c__endo -> atp_c`).
  - **Caught and fixed a real bug in `merge_networks.py`** while building
    this: `parse_reaction_line`'s regex required the line to end exactly at
    the first `;`, so it silently failed to match real BiGG-derived lines
    with a trailing `; comment` (e.g. `R0: ... => ...; PFK:
    Phosphofructokinase`) -- these lines passed through UNRELABELLED,
    producing duplicate generic `R0`/`R1`/... reaction names the instant
    both host and symbiont were derived from the same real file (the
    hand-written toy-model files have no such comments, so this path was
    never exercised there). Fixed by splitting off the comment before
    parsing and reattaching it after. Regression-checked: toy model result
    unchanged after the fix (still E0=22, hybrid=1/1 EPM, exactly as
    before).
  - **Result**: host alone = 15 EPMs (sizes 13-17, mean 15.1 -- matches the
    companion paper's own published e_coli_core aerobic-core numbers
    exactly, a nice cross-check). Symbiont alone = same (identical
    reconstruction, same food). Merged = 27 EPMs, sizes up to 30, mean 28.2
    -- **100% of merged EPMs (27/27) are hybrid** (draw on both host- and
    symbiont-tagged species). Mean size nearly doubled (15.1 -> 28.2) from
    a two-reaction interface. E0 (food closure) itself did NOT grow
    (26 vs 26 species) -- unlike the toy model's Fe-S case, this is
    complexification via EPM re-integration/hybridisation of an *already*
    -reachable space, not via reaching new species. **This is a genuinely
    interesting theoretical distinction worth foregrounding in the
    report: two distinct endosymbiotic-complexification mechanisms --
    (1) capability-gain (E0 grows, new species become reachable only
    jointly -- toy model) vs. (2) re-integration (E0 unchanged, but the
    SAME reachable space reorganises into far fewer, far larger, mutually-
    dependent modules -- real mitochondrial-type case).** Log saved to
    `outputs/mito_case_analysis.log`.
  - Files: `real_data/mito_host_fermentative.txt`,
    `mito_symbiont_aerobic.txt`, `mito_merged.txt`,
    `build_mitochondrial_case.py`.
- [t3] **Real chloroplast-type merger (dark variant) DONE, also dramatic.**
  `real_data/build_chloroplast_case.py`: host = S. cerevisiae (iND750,
  standard 7-species core food), symbiont = Synechocystis (iJN678),
  genuinely different organisms (first real cross-organism relabelling
  test -- worked cleanly, no further bugs found). Interface: real
  triose-phosphate-translocator route, `XPORT_G3P: g3p_c__endo -> g3p_c`
  (fixed carbon out, the actual textbook TPT substrate) +
  `XPORT_CO2: co2_c -> co2_c__endo` (respired carbon back in). "Dark"
  variant = symbiont does NOT get photon_e (isolates the interface's own
  effect from simply switching the symbiont to photoautotrophic).
  - Host alone: 152 EPMs, mean 42.9, max 50 -- matches companion paper's
    published iND750 aerobic-core numbers exactly (cross-check passed).
  - Symbiont alone (dark): 63 EPMs, mean 24.0, max 33 -- matches companion
    paper's iJN678 aerobic-core numbers exactly too.
  - Merged: 221 EPMs, mean 66.0, max 75 -- **100% hybrid again (221/221)**.
    Mean size (66.0) is almost exactly ADDITIVE (42.9+24.0=66.9) rather
    than fusion-like -- and count went UP slightly (215->221, +6) rather
    than down. This is a THIRD structural signature, distinct from both
    toy (capability-gain, count unchanged at 2->1... wait toy count fell
    2->1) and mitochondrial-type (classic fusion, count fell 30->27): here
    it's size-additive with mild proliferation, not fusion by the
    Section-2.1 count-based definition, but still 100% hybrid and a huge
    absolute size jump (max 50 -> 75). Need to characterise this pattern
    properly in the report -- three cases now, three somewhat different
    quantitative signatures, all sharing the 100%-hybrid qualitative
    signature. E0 grew modestly (61->63, +2).
  - Log saved to `outputs/chloro_dark_analysis.log`.
  - "Light" variant (symbiont ALSO gets photon_e, biologically complete
    picture) launched, not yet complete as of this note -- check
    `outputs/chloro_light_analysis.log` once copied over, or the live
    background task.
- [t3] Chloroplast-type LIGHT variant also done: merged = 221 EPMs, mean
  69.0, max 78 (vs dark's max 75) -- light gives a modest extra boost on
  top of the interface effect, as expected (symbiont already gets glucose
  in both variants, so light is additive, not transformative, for THIS
  comparison). 100% hybrid here too. Log: `outputs/chloro_light_analysis.log`.
- [t3] iAF1260 targeted trace-metal fusigenic search DONE -- cross-validates
  the companion paper directly: mobd_e/tungs_e (the molybdenum/tungsten
  cofactors specifically named in that paper) both show real individual
  fusigenic effects (Delta_count=-1, Delta_mean=+2.0 each); fe2_e is
  actually the single strongest individual candidate (Delta_mean=+5.0);
  a cluster of ni2_e/cobalt2_e/mn2_e/mg2_e/zn2_e/k_e tie at Delta_mean=+3.0.
  All 15/15 candidates had SOME fusigenic effect (0/15 inert) -- consistent
  with the companion paper's full-native-medium finding (all cofactors
  together tripled mean EPM size) being the sum of many individually-modest
  single-metal contributions. Log: `outputs/iAF1260_tracemetal_fusigenic.log`.
- [t4] All 3 figures built and visually verified:
  `figures/fig_toy_model.png` (caught+fixed a real arrow-direction bug:
  code was normalising interface arrows to always draw host->symbiont
  regardless of actual direction, silently reversing 2 of 3 arrowheads --
  caught by looking at the rendered image, not by any computation issue),
  `figures/fig_complexification_summary.png` (all 4 cases, log-scale count
  panel + min-max-with-mean size panel, matches established house style
  from the companion paper's figures), `figures/fig_fusigenic_search.png`
  (3-panel: toy host, e_coli_core, iAF1260).
- [t5] **PROJECT COMPLETE.** `report/REPORT.md` written (11 sections: summary,
  motivation, framework, toy model, fusigenic search results, real mergers
  x2, two-mechanisms discussion, limits/falsifiable prediction, errors-caught
  transparency section, scoped-but-not-run honest accounting, file index).
  Every number in it re-verified against the raw logs in `outputs/` before
  finalizing (spot-checked mito, chloro dark/light, and re-ran the toy model
  live to confirm 8/12/22 one more time -- all matched exactly). Cleaned up
  `scripts/__pycache__`.

## POST-COMPLETION EXTENSION (bonus, time remained in the 10h budget)
- [t6] Built `scripts/interface_knockout.py` (REPORT.md Section 9's
  highest-value scoped-but-not-run item): removes one interface reaction
  at a time, recomputes EPMs, reports hybrid-EPM count/mean/max with that
  reaction gone vs. the full interface.
- [t6] **Toy model result (genuinely informative, not just a sanity check):**
  knocking out XPORT_PYR alone: NO change (still 1 hybrid EPM, 22 species).
  Knocking out XPORT_ATP alone: NO change either. Knocking out XPORT_FES
  alone: hybrid EPM shrinks 22->20 species (loses fescluster_h + macromol_h,
  exactly as designed). **Only XPORT_FES is load-bearing** -- XPORT_PYR and
  XPORT_ATP are individually REDUNDANT once merged, because both host and
  symbiont already produce their own pyruvate/ATP internally (the interface
  doesn't add NEW reachability for those two, only for Fe-S cluster, which
  neither side can make alone). Worth being explicit about this distinction
  in the report: "biologically plausible transporter" != "structurally
  load-bearing for EPM reachability" -- these can and do diverge, and the
  knockout tool is what tells them apart.
- [t6] **Real mitochondrial-type result (surprising, real, worth reporting
  honestly):** knocking out XPORT_PYR alone OR XPORT_ATP alone gives the
  SAME result either way: hybrid EPM count goes UP slightly (27->28) with
  UNCHANGED mean/max size (28.2/30). Neither individual interface reaction
  is uniquely load-bearing in this real genome-scale case -- the real
  network's own internal redundancy (multiple real routes connecting
  ATP/pyruvate pools -- ADK1, PYK, PPS, etc., all still present in both
  host and symbiont) means either single transporter alone is already
  sufficient to achieve full hybridisation; they are functionally
  redundant with EACH OTHER at the EPM-reachability level, unlike the toy
  model's XPORT_FES which has no redundant alternative route. This is a
  genuine, real disanalogy between the deliberately-minimal toy model and
  real metabolic network redundancy, and is itself a useful methodological
  lesson: real networks may need MORE interface reactions knocked out
  simultaneously (or a genuinely irreplaceable one, like the toy model's
  Fe-S cluster) before any single-knockout shows the "load-bearing" signal.
  Log: `outputs/mito_knockout.log`.
- [t6] Chloroplast-dark knockout launched (background, real genome-scale
  network ~1854 species/1543 ERCs merged, expect ~3-5 min for 3 runs:
  full + 2 single-knockouts) -- check `outputs/chloro_knockout.log` once
  copied over, or the live background task, before writing this up in the
  report.
- [t6] NEXT: once chloroplast knockout completes, add a new REPORT.md
  section (after Section 6, before Section 7 Discussion) presenting all
  three knockout results together, and update Section 9's "scoped but not
  run" list to move this item to "done" with a forward-reference.

- [t7] Added Section 6b (interface knockout results) to REPORT.md, updated
  the falsifiable-prediction paragraph in §7, updated §9's scoped list,
  and updated the §0 summary to reflect the knockout finding.
- [t7] Final read-through caught and fixed two numeric inaccuracies before
  calling this done: (1) "mean EPM size grows by 40-170%" in §0 was never
  actually computed from the real numbers -- recomputed properly
  ((merged_mean - better_partner_mean) / better_partner_mean for all 4
  cases) and it's actually 54-87%, fixed; (2) "1 of 5 real interface
  reactions" undercounted -- toy(3)+mito(2)+chloro_dark(2)=7 reactions
  were actually tested across all three knockout runs, not 5, fixed to
  "1 of 7". Lesson: even in the report-writing phase, don't trust summary
  arithmetic without recomputing it from the logged source numbers.

## POST-COMPLETION: PNAS paper (user request, new session)
- [t8] Built `paper_pnas/` -- a 5-page PNAS-formatted paper (real
  `pnas-new.cls` template, sourced via curl from a maintained community
  repo since PNAS doesn't distribute the class file standalone) condensing
  REPORT.md, with THREE real fixes made along the way:
  1. Read the user's own prior paper (Veloz & Flores 2021, *Complexity*,
     "Reaction Network Modeling of Complex Ecological Interactions:
     Endosymbiosis and Multilevel Regulation" -- real coral/Symbiodinium
     case study, KINETIC not structural/COT modelling) directly from the
     PDF (via WebFetch->binary->Read, since Wiley/Hindawi paywalled the
     summarized-fetch route). That paper's own text explicitly names
     chemical organization theory as unaddressed future work -- now cited
     and used as the paper's direct throughline in the Introduction and
     Discussion, not just a bibliography entry. Also traced and cited its
     precursor (Veloz & Flores 2020/2021, *Soft Computing*).
  2. Regenerated the toy-model network figures using pyCOT's OWN native
     visualizer (`src/pyCOT/visualization/rn_visualize.py`:
     `create_bipartite_graph_from_rn` + graphviz), per explicit
     instruction, replacing the earlier hand-rolled matplotlib figure.
     graphviz's `dot` binary was installed but not on PATH in this shell
     (`C:\Program Files\Graphviz\bin`) -- fixed via `os.environ["PATH"]`
     inside the script. Also had to switch from the default top-to-bottom
     layout (unusably tall/narrow for the ~20-node merged network, first
     attempt was 4985px tall) to `rankdir=LR` for print legibility --
     graph CONSTRUCTION stayed 100% native, only render orientation
     changed.
  3. **Caught two real errors while reviewing the compiled PDF, both
     fixed**: (a) the text cited "Fig. 2c" for knockout results but that
     figure only has panels (a)/(b) -- no knockout panel exists; fixed by
     replacing the false figure reference with a real Table 2 (the
     knockout numbers were always tabular, not naturally a plot). (b) the
     fusigenic-search figure's title, generated by an earlier script
     (`make_fig_fusigenic.py`), literally said "Section 4.1 of THEORY.md's
     Question 1" -- an internal repo file reference that must never appear
     in a rendered figure meant for outside readers. Removed. Also found
     and fixed a THIRD issue purely by inspecting the compiled PDF: the
     downloaded `pnas-new.cls`'s watermark was hardcoded to the template
     repo's own maintainer's name ("DERECK de MEZQUITA") -- would have
     appeared diagonally across every page of a paper attributed to a
     different author. Changed to "DRAFT".
  - Also fixed real missing-package errors during compilation (lettrine,
    mdframed, xifthen, draftwatermark, sidecap, needspace, zref,
    everypage, preprint [->authblk], auxhook, collectbox -- the PNAS
    class pulls in far more than the Bioinformatics one did) by first
    trying `-disable-installer` to fail fast and enumerate what was
    missing, then just re-enabling the auto-installer (already fixed to
    `[Auto]Install=1` earlier this session) once individual `miktex
    packages require` calls got tedious -- it worked cleanly with no
    hang, confirming that earlier session's MiKTeX fix is durable.
  - Final: 5 pages, 3 figures (toy network composite, fusigenic search,
    complexification summary), 2 tables, 13 references (all cited, all
    verified against primary sources -- several via the user's own
    Veloz & Flores 2021 paper's own reference list, transcribed directly
    from the PDF rather than trusted from a secondary summary).
  - Files: `paper_pnas/main.tex`, `bibliography.bib`, `pnas-new.cls`
    (locally patched, see above), `pnas-new.bst`, `pnasresearcharticle.sty`,
    `widetext.sty`, `main.pdf`.

## FINAL STATUS: DONE (including the knockout extension).
Deliverables: `THEORY.md` (framework), `report/REPORT.md` (full report,
10 sections + 6b), 3 figures in `figures/`, all code in `scripts/` +
`real_data/build_*.py`, all raw logs in `outputs/` (including 3 knockout
logs), toy model in `toy_model/`. Every number in the final report was
either copied directly from a log or recomputed and double-checked during
the final read-through pass.
If resuming for further work (not required -- REPORT.md §9's remaining
scoped items are all genuine "future work", not loose ends): the
interface-richness sweep (single-metabolite -> fully-open interface) is
the most natural next step, since it would directly explain the open
question in REPORT.md §6 (why the chloroplast-type case shows an
additive/proliferative pattern while the mitochondrial-type case shows
classic fusion).

## Key file locations
- `THEORY.md` — the framework, read this for all definitions.
- `scripts/merge_networks.py` — generic compartmentalised-union + interface
  tool (Question 2 machinery). [status: TBD]
- `scripts/fusigenic_inflow_search.py` — generic per-species inflow sweep
  (Question 1 machinery). [status: TBD]
- `toy_model/` — hand-built glycolysis-host / TCA+ETC-symbiont toy example.
- `real_data/` — BiGG-based mitochondrial-type and chloroplast-type mergers.
- `report/` — final write-up.

## Known-good reference points from prior work this session
- `pyCOT.analysis.organizations`: `build_rndata`, `compute_ercs`,
  `build_hierarchy`, `compute_synergies_basis_first`,
  `compute_complementarities`, `epm.compute_epms` — the exact call sequence
  used throughout `projects/COT_Fundamental_Generators_Exploration/scripts/
  run_ecoli_epm_comparison.py` and `run_cross_organism_epm_comparison.py`.
  EPM size of a mask = `bin(mask | rn_data.E0_mask).count('1')`.
- `pyCOT.io.functions.read_txt(path, exact_names=True)` reads the simple
  `Name: lhs => rhs;` text format used throughout this repo.
- Always run long computations with `PYTHONIOENCODING=utf-8
  PYTHONUNBUFFERED=1 python -u ...` — box has had silent-buffering issues.
- iJN678 (Synechocystis) and iND750 (S. cerevisiae) BiGG files already
  verified working in `data/biochemical_databases/BiGG/`.

## 2026-12-19 -- SSM vs SM structures and the similarity sweep (complementarity index)
- LP: endosymbiosis_irreducibles now uses irreducibles.SelfMaintenanceLP (matrix built
  once); agrees with check_self_maintenance on 75/75 sampled irreducibles; a whole pair
  takes 1-3 s of LP (was ~1 h for iVS941+Pd1222 with --lp).
- `--lp` tests every irreducible of host, symbiont and merger -> structures_SSM.png and
  structures_SM.png (SM = irreducible SOs that are organizations; covers within the
  family), {host,symbiont,merged}_{SSM,SM}.html, composition.png (SSM and SM counts,
  cumulative sizes). New row field novel_metabolic (a novel reaction with all species in
  one compartment).
- run_endosymbiosis.py: ORGANISMS registry (any organism host or symbiont), STANDARD
  medium, `--set cases|sweep|all`, `--worker k/n`, `--skip-done`; similarity (Jaccard of
  metabolites, all and live) in summary.json. complementarity_index.py ->
  outputs/runs/complementarity_index.{csv,png}.
- Sweep (47 runs, all complete): hosts iMM904 and iAF692 x 16 symbionts, iML1515 x 13
  graded relatives (the first two hosts leave a similarity gap 0.4-0.7), + the 2 RUNS cases.
- Findings: SM emergence is rare (0-5 novel/interdependent organizations per merger,
  shares <= 0.066). It is 0 for identical/near-identical pairs (J >= 0.89, except
  iMM904+iND750: inositol uptake), present in most of the E. coli mid-range relatives
  (J 0.48-0.75: Klebsiella, Salmonella x2, P. putida iJN1463; not Yersinia), and sporadic at
  low similarity (B. subtilis with all three hosts, yeast in E. coli). SSM complementarity
  INCREASES with similarity (E. coli + itself 0.25): at SSM level "depends on the partner"
  also counts redundancy (the copy makes what the host makes); the LP removes it.
  Most SSM novelty is transport (symbiont transporters meeting host cytosol); metabolic
  novelty never survives the LP except 1 reaction (iMM904 + iYO844).
- Largest single emergent organization: iMM904 + iYO844 I667 (446 sp), two-way
  cross-feeding (host takes chorismate, CMP, GMP, phosphoserine; symbiont takes
  nucleobases, hexose-P, glyoxylate, inositol, malate, serine).
- Open: SM family = Irr intersect Org misses organizations that are joins of non-org
  irreducibles. Largest organization (ecoli_lib.maximal_organizations largest_only) on
  iMM904+iRC1080: 318 s, node cap 5000 hit (lower bound 379 sp) -> not yet used.
  Similarity is partly annotation depth (iJR904 vs iML1515: 0.50).

## 2026-12-19 -- Gains, losses and the environment screen (47 runs, LP)

Scripts: `scripts/gain_loss_env.py` (fates + supply screen), called from
`run_endosymbiosis.py` under `--lp`; summaries in `complementarity_index.py`
(`gain_loss.png`, `environment_summary.csv`). Per run: `partner_fates.csv`,
`env_screen.csv`, `env_species.csv`.

**Fates of the partners' irreducible organizations** (totals over 47 runs).
Host: 2470 organizations; 2159 kept autonomously, 172 kept only with the
symbiont, 16 rescued, 55 lost, 68 undecided (node cap 300). Symbiont: 2651;
2447 autonomous, 39 with partner, 101 rescued (81 of them Pd1222 in
iVS941), 18 lost, 46 undecided.

1. Host losses are small pools the symbiont can take up: L-rhamnose/rhamnulose,
   xylose, fructoselysine, acetyl-maltose (E. coli host); biotin, galactose
   with inositol or mannose, phytate (yeast host); deoxyuridine, thymidine,
   glutathione (M. barkeri host); Mn2+ (iVS941 + Synechocystis). The
   symbiont's import is an irreversible drain on a pool the host can only
   interconvert. The biotin loss in yeast occurs exactly with the symbionts
   that have `btn_e` (iMM904, iND750, iML1515, iHN637, iAF692). For the others,
   having the transporter is necessary but not sufficient (E. coli has gal_e
   and causes no galactose loss).
2. Host loss increases with similarity in the E. coli series (0 for J<0.5,
   3 for J 0.58-0.74, 2-4 for J>=0.84; yeast loses 3 with iND750 and with
   itself): close relatives share the uptake systems, so a partner is a
   competitor for the host's internal pools.
3. Symbiont losses are respiratory/redox organizations (nitrate/nitrite,
   menaquinone, ubiquinone, Fe-S, superoxide, H2O2) of E. coli, Mtb,
   G. metallireducens, B. subtilis inside yeast or M. barkeri: the
   anaerobic-respiration modules that the host cytosol cannot balance.
   Read as relaxed selection, they are gene-loss predictions.

**Environment screen** (supply LP, environment-compatible = `_e` in some
free-living BiGG model). Hybrid (novel/interdependent) non-SM irreducibles:
6292 cytosol-reading conversions to SM; 2137 keep the dependence, 1903
replace the partner. External reading (through host `_e`): 219 keep, 454
replace; most deficits are not importable by the host.

4. By raw count the cytosol supply is dominated by carrier pools (AMP, NAD,
   DHAP, FMN, adenosine, riboflavin, G1P); these are equally needed in the
   partners alone (solo controls), so they are not specific.
5. Enrichment against solo controls (share in keeps-conversions / share in
   solo conversions, >=4 runs) singles out iron: Fe3+, enterobactin and
   Fe-enterobactin, ferrioxamine, ferrichrome, aerobactin, Fe-hydroxamate
   (enrichment 8-325, almost absent in solo). Also D-xylonate (47), adenosyl-
   cobalamin (14), urate, R-glycerate.
6. External reading: pyruvate, succinate, fumarate, aspartate, glutamate,
   threonine, asparagine, ferric dicitrate (enriched 3-11). Pyruvate and
   glutamate match Sorensen 2015's FBA preferences (cooperative symbiont:
   arginine + pyruvate; selfish: glutamate).

Open: validate the top environments by rerunning with the augmented medium;
resolve the 114 undecided fates (raise NODE_CAP).
