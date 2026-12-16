# The organizations of *Escherichia coli* metabolism: autocatalytic cores, carrier pools and the oxygen extension

*Working article, Decomposition_Theorem project, December 2026. Scripts and data: `projects/Decomposition_Theorem/ecoli/`.*

## 1. Introduction

Chemical Organization Theory (COT) describes a reaction network by the sets of species that can persist together. Such a set must be closed, so that it produces nothing outside itself, and self-maintaining, so that some flux of its own reactions does not net consume any of its species. A genome-scale reconstruction of *E. coli* contains thousands of reactions, many of which belong to pathways that are inactive under any given medium. Hence the question is not only whether the reconstruction contains an organization, but which organization is selected by a medium, what its internal structure is, and what this structure says about the organism.

In this article we study about 70 BiGG reconstructions: five successive reconstructions of strain K-12, 52 strain-specific *E. coli* models, eight *Shigella* models and three Enterobacteriaceae outgroups. We place them on common media, compute the largest organization each medium allows, and decompose it with the Decomposition Theorem into catalysts E, an overproducible set F and fragile circuits. The article makes three biological claims and one methodological one.

1. In a genome-scale reconstruction, every small-molecule cofactor (ATP, NAD(P), CoA, FAD, quinones) is overproducible. The only fragile circuits left are pools of protein or RNA carriers that metabolism recycles but cannot synthesize: acyl carrier protein, thioredoxin, glutaredoxin, flavodoxin, the Isc/Suf Fe-S scaffolds, MoaD and tRNA^Glu. The fragile circuits therefore mark the boundary between metabolism and the genetic machinery.
2. The medium alone generates very little: its closure contains 69 of the 1,222 species of the organization of iML1515 on glucose. The remainder is autocatalytic and must be inherited. Given the carrier pools, three small molecules suffice to restart the whole organization: a nucleoside triphosphate, a nicotinamide cofactor and CoA.
3. The organization does not depend on the carbon source. It depends on the electron acceptor, and the aerobic organization strictly contains the anaerobic one. Auxotrophic lineages, above all *Shigella*, lose the growth organization on minimal medium, because their NAD pool turns from overproducible into a pool that is only recycled.
4. Methodologically, we give an exact procedure for the maximal organizations of a closed set. It needs neither the enumeration of semi-organizations nor one LP per species. It agrees with exhaustive enumeration on all 765 networks of the BioModels corpus, and it handles genome-scale models in seconds.

The article is organized as follows. Section 2 describes the data and the methods. Section 3 presents the results for the K-12 reconstructions, the minimal seeds, the media and the strains. Section 4 discusses the biological reading and its limits.

## 2. Data and methods

**Models and media.** The BiGG models, converted by `bigg_to_pycot.py`, encode one medium each: the exchange reactions that the BiGG default bounds open for uptake appear as inflow reactions. To compare models on equal terms, `ecoli_lib.load_model` removes every inflow and writes one inflow for each species of a common medium that the model exchanges. The base medium is the salt set of the iML1515 default (M9 salts and trace elements). On top of it we use glucose, glycerol, acetate or succinate, each with O2; glucose without O2; glycerol plus fumarate without O2; glucose plus nitrate without O2; and a rich medium (glucose, O2, the 20 amino acids, five nucleosides and seven vitamins).

**Largest organization.** Let X^max be the maximal semi-organization, i.e. the union of the live ERCs. Every organization O ⊆ X^max has a flux that is positive on its reactions R_O and does not net consume its species. Since O is closed, the same flux is self-maintaining for all of R_{X^max}. Therefore R_O lies in the support R_live of a maximal-support self-maintaining flux of X^max, which one LP computes. Three deletions follow, each of which removes only species that no organization can contain:
- species that no reaction of R_live touches;
- the single non-inflow reactant of a blocked reaction;
- the single non-inflow reactant of a reaction that produces outside the current set.

These deletions are iterated to a fixed point. If no reaction is then blocked, the set is the greatest organization. Otherwise every organization misses some reactant of a blocked reaction, and we branch on which one (`ecoli_lib.maximal_organizations`). Because pyCOT requires organizations to be connected once the inflow species are removed, the maximal organizations are the connected components of the maximal closed self-maintaining sets. This procedure reproduces the maximal organizations obtained by exhaustive enumeration and LP on all 765 networks of the BioModels corpus. For the genome-scale models we use a branch-and-bound variant that returns the largest such set, O*, exactly. Over all model × medium runs it needed at most 560 branch nodes; most runs needed fewer than 50.

**Decomposition.** The Decomposition Theorem writes a closed set X as the disjoint union of the catalysts E, the maximal simultaneously overproducible set F, and fragile circuits D_j, which are the classes of the remaining species under dynamical connection. X is an organization iff each D_j is self-maintaining along the reactions that consume it. By the alternative theorem of linear inequalities, a species s is not overproducible iff some z ≥ 0 with z_s > 0 satisfies z^T S_X ≤ 0. Since such vectors form a convex cone, a single LP that maximizes the number of positive entries of z returns all non-overproducible species at once (`ecoli_lib.fast_decompose`). The result is identical to the per-species LP of `pyCOT.analysis.decomposition` on 725 semi-organizations of e_coli_core and iAB_RBC_283, and about ten times faster. The same duality gives the interpretation of the circuits: in an organization, a vector z of this kind is an exact nonnegative conservation law of the active reactions. Hence a fragile circuit is a conserved moiety pool, and no species of F lies in such a pool. We verified this on all organizations of e_coli_core and iAB_RBC_283.

**Seeds.** A seed is a set Z of species such that the closure of the medium together with Z contains every reactant of the biomass reaction. We draw candidates from the biomass reactants (optionally also from the carrier species) and compute minimal seeds by greedy deletion in many random orders. A species that appears in every minimal seed found belongs to the obligate seed (`seeds.py`).

**Growth.** We say that a model grows on a medium when the biomass reaction belongs to O*. As an independent check, `fba_check.py` decides by LP whether some v ≥ 0 with S v ≥ 0 and v_biomass = 1 exists. Where growth is infeasible, `blocked_biomass.py` lists the biomass reactants that cannot be net produced.

## 3. Results

### 3.1 The composition of the organization along the K-12 reconstructions

![K-12](outputs/figures/k12_composition.png)

*Figure 1. The largest organization O\* on aerobic M9 glucose, split into the species generated by the medium alone (blue), the overproducible species outside that closure (orange) and the fragile-circuit species (green). The right-hand column lists the carrier pools in the circuits.*

In e_coli_core the organization has 68 species and contains a single fragile circuit of 12 species. That circuit joins the adenylate, NAD, NADP, CoA and ubiquinone pools. These pools are self-maintaining but not overproducible, because the core model recycles the cofactors without synthesizing them. Four of the 16 biomass reactants (ATP, NAD, NADPH and acetyl-CoA) belong to this circuit. From iJR904 onwards, the cofactors are synthesized de novo, and all of them move into F. The circuits that remain are pools of carriers of a different kind. These are proteins or tRNAs that are charged and discharged by metabolism but whose synthesis is not part of the reconstruction: ACP with its 50 to 60 acyl forms, thioredoxin, glutaredoxin, flavodoxin, the Isc and Suf Fe-S scaffolds, MoaD and tRNA^Glu. Each newer reconstruction models more of this chemistry explicitly, and accordingly the number of circuits grows from 6 (iJR904) to 11 (iML1515). All of them are self-maintaining, and none of the biomass reactants of a genome-scale model belongs to a circuit.

The decomposition therefore separates two modes of persistence. A species of F persists because the organization can make more of it than it uses. A species of a circuit persists only because the organization recycles it: its amount is conserved by the active reactions. In the genome-scale models, the second mode is restricted to macromolecular carriers. In this sense the fragile circuits locate exactly the points where metabolism depends on molecules that are made by translation.

### 3.2 What a cell must inherit

The closure of the medium is very small: 69 species for iML1515 on aerobic glucose, against 1,222 in O*. Consequently 54 of the 66 biomass reactants are overproducible in O* but cannot be generated from the medium alone. They are autocatalytic in the sense of Kun, Papp and Szathmáry (2008), because their synthesis requires species of the same kind. The minimal seeds make this precise.

| model | minimal seed (biomass reactants only) | obligate members | minimal seed when the carrier pools are given |
|---|---|---|---|
| e_coli_core | 5 | ATP, NAD, NADPH, acetyl-CoA | — (no carriers) |
| iJR904 | 8–9 | Cys, dATP, dCTP, dGTP, LPS | — |
| iAF1260 | 11–14 | the above + protoheme, siroheme, lipid A precursor | — |
| iJO1366 | 17–19 | the above + Fe-S cluster, biotin, TPP, Mo cofactor, undecaprenyl-PP, octaprenyl-hydroxyphenol | — |
| iML1515 | 16–19 | as iJO1366 except the Mo cofactor, plus two phosphatidylethanolamines | 3 (e.g. GTP + NAD + succinyl-CoA; ATP + CoA + Asn) |

Every obligate member of the genome-scale seeds is a product whose synthesis passes through a carrier pool. We verified this directly for iJR904, iJO1366 and iML1515. Without the carrier species, no obligate member lies in the closure of the medium together with all other biomass reactants. Once the carrier species are added, every obligate member does. The biochemistry is consistent with this. For example, the dNTPs require ribonucleotide reductase reduced by thioredoxin or glutaredoxin; cysteine requires PAPS reductase reduced by thioredoxin; and the Fe-S clusters require the Isc/Suf scaffolds. The membrane lipids, lipid A and biotin require ACP, and protoheme requires glutamyl-tRNA^Glu. When the carrier species are offered as candidates as well, the minimal seed of iML1515 shrinks from 16–19 species to 8–11, and it contains one member of each carrier pool. When the carrier pools are given outright, three small molecules suffice: a nucleoside triphosphate (ATP or GTP), a nicotinamide cofactor (NAD or NADP, or aspartate/asparagine, from which NAD is made de novo) and CoA (or succinyl-CoA). The seed of the core model, {ATP, NAD, NADPH, acetyl-CoA}, consists of the same three cores; NADP appears separately because the core model lacks NAD kinase.

Hence the organization of *E. coli* rests on three small-molecule autocatalytic cores (energy, redox and acyl transfer) together with a set of conserved macromolecular carrier pools. Both must be passed on at division. However, only the cores can be amplified by metabolism itself.

### 3.3 Media: the carbon source does not change the organization, the electron acceptor does

![media](outputs/figures/media_hasse_iML1515_cytosol.png)

*Figure 2. Inclusion diagram of the largest organizations of iML1515 on nine media, counting cytosolic species. Media with the same organization share a box. Each line is a cover of the inclusion order and is labelled with the species gained. Green boxes contain the biomass reaction.*

Glucose, glycerol, acetate and succinate yield the same cytosolic organization (852 species). The four whole-cell organizations differ only in the uptake transporters of the carbon source. Thus the catabolic routes for each substrate are already part of the organization on any other substrate. The medium selects among the fluxes the organization admits, not the organization itself. The electron acceptor, by contrast, changes the organization.

The anaerobic organization (827 species, the same with or without fumarate) is strictly contained in the aerobic one. The cover from the anaerobic to the aerobic organization adds 25 cytosolic species (31 in total) and 82 reactions, and removes nothing. The added module consists of ubiquinone and its biosynthesis (the O2-dependent hydroxylations), the aerobic respiratory chain (cytochrome bo3 and bd oxidases, NADH dehydrogenase I, succinate dehydrogenase) and the O2-dependent oxidases (protoporphyrinogen oxidase, pyridoxine-phosphate oxidase, L-aspartate oxidase). It also contains a module of oxidative damage and repair: H2O2, superoxide, methionine sulfoxides and their reductases, and Fe-S cluster damage. Nitrate respiration adds only nitrate and nitrite to the anaerobic organization and is not contained in the aerobic one. The rich medium adds the uptake of vitamins and glutamine, and a single cytosolic species (thiamine).

Two remarks are in order. First, the inclusion "anaerobic ⊂ aerobic" means that the switch to aerobiosis is an extension of the organization by one module that is coherent in itself: oxygen brings its uses and its damages together. This agrees with the view that aerobic metabolism was layered onto an anaerobic core. Second, organizations are not monotone in the medium. On salts alone the largest organization (76 cytosolic species, no growth) contains reversible pairs, such as xylose/xylulose and rhamnose/rhamnulose, which cycle without loss. Adding glucose removes them: ATP enables the corresponding kinases, and these drain pools that nothing refills.

### 3.4 Strains, *Shigella* and auxotrophy

Growth in the COT sense (the biomass reaction lies in O*) agrees with LP growth feasibility in all 217 model × medium pairs compared (69 models on aerobic glucose, anaerobic glucose and the rich medium, plus the K-12 models on acetate and glycerol). The reconstructions that cannot grow on aerobic M9 glucose are the following; the same models fail on anaerobic glucose. The reconstructions that cannot grow on this medium are the following.

| model | group | biomass reactants that cannot be net produced | grows on rich medium (LP) |
|---|---|---|---|
| iECDH10B_1368 | K-12 cloning strain DH10B | Leu | yes |
| ic_1306 | UPEC CFT073 | Trp | yes |
| iECUMN_1333 | UPEC UMN026 | NAD, NADP | yes |
| iSF_1195, iSFV_1184, iSSON_1240, iS_1188 | *S. flexneri* 2a, 5, *S. sonnei*, *S. flexneri* 2a | NAD, NADP (iSF_1195 also Met, SAM, biotin) | yes |
| iSBO_1134 | *S. boydii* | NAD, NADP, TPP | yes |
| iSbBS512_1146 | *S. boydii* BS512 | TPP | yes |
| iSFxv_1172 | *S. flexneri* Xv | NAD, NADP, THF and its derivatives | no (folate is not exchanged) |
| STM_v1_0, iYS1720 | *Salmonella* Typhimurium | Fe3+ (reconstruction gap, Section 4) | no |

Thus 49 of the 52 *E. coli* strain models grow on minimal glucose, whereas only one of the eight *Shigella* models does (*S. dysenteriae*, iSDY_1059). The dominant defect is the loss of de novo NAD synthesis. This is the known pathoadaptive inactivation of the quinolinate pathway (nadA/nadB) in *Shigella*, and the models reproduce it.

The organizations show what this loss means structurally. In six of the seven NAD-auxotrophic models the largest organization on glucose still exists (1,042 to 1,143 species), but it excludes the biomass reaction. The exception is iSFxv_1172, which also cannot make folate; its largest organization collapses to 126 species. Within it, NAD and NADP are no longer overproducible. They lie in a self-maintaining fragile circuit of 80 to 85 species, which also absorbs the protein carrier pools, because NAD(P) dynamically connects them. The biomass reaction drains NAD, which the circuit can only recycle, so no organization contains both. In the maximal semi-organization of all seven models the same pool is part of a failing circuit of 181 to 243 species. On the rich medium nicotinate is available, NAD is made by the salvage pathway, it becomes overproducible again, and growth is restored. Auxotrophy therefore takes an autocatalytic core of Section 3.2 and turns it back into a conserved pool. This is the converse of the passage from the core model to the genome-scale models in Figure 1, and the same status that the cofactor pools have in the erythrocyte model.

Averaged over the groups, the *Shigella* models have about as many irreducible semi-organizations as the *E. coli* strains (600 against 581) and a comparable number of elementary ones (216 against 201). The reductive evolution of *Shigella* is therefore not visible as a loss of modules in the lattice. It is visible as a loss of autonomy, namely as cofactor pools that fall from F into the fragile circuits. On the rich medium all 52 *E. coli* strain models and seven of the eight *Shigella* models grow. Moreover, the NAD(P) circuit disappears from every *Shigella* organization, which confirms that the circuit records the missing synthesis and not a property of the pool as such. Finally, the nesting of Section 3.3 is not particular to iML1515: in 68 of the 69 models the anaerobic organization is contained in the aerobic one, which adds between 2 and 38 species. The only exception is iSFxv_1172, whose organization has collapsed. All numbers are in `outputs/summary.csv`.

## 4. Discussion

We set out to read the BiGG reconstructions of *E. coli* through their organizations and their decompositions. Three results stand out.

First, the fragile circuits of a genome-scale organization are pools of macromolecular carriers. The Decomposition Theorem characterizes them as conserved, recycled, non-overproducible pools, and this matches the biological status of these carriers as molecules supplied by translation rather than by metabolism. The small-molecule cofactors, which form exactly such pools in the core model, are overproducible once their biosynthesis is included. The comparison between e_coli_core and iML1515 thus shows in COT terms what metabolic autonomy means: a cofactor becomes part of F when the organism synthesizes it. The same reading applies to the human erythrocyte model iAB_RBC_283 studied earlier, whose organizations carry adenylate, NAD, CoA and CDP-carrier circuits because the erythrocyte has lost the corresponding biosyntheses.

Second, the closure of the medium is a small fraction of the organization. The rest depends on three autocatalytic cores and on the carrier pools. This is a structural statement about heredity at the level of metabolism: a daughter cell can only resume metabolism if it receives at least one member of each core and each carrier pool. The minimal seeds and their obligate members can be compared directly with the obligatorily autocatalytic metabolites identified by network expansion (Kun et al. 2008, Genome Biology 9:R51). In our framework they correspond to species of F that lie outside the closure of the medium.

Third, the carbon source does not alter the organization, while oxygen extends it by a strictly nested module. A facultative anaerobe therefore moves along one cover of the organization lattice when oxygen appears or disappears. Since a cover is the elementary unit of structural change in the Hasse diagram, this gives a concrete instance of the structural change studied in this project. Auxotrophy acts in the opposite direction. In *Shigella* the loss of de novo NAD synthesis returns the NAD pool from F to a fragile circuit, and the growth organization on minimal medium disappears (Section 3.4). Hence the passage of a cofactor between F and the fragile circuits is a structural marker of metabolic autonomy and of its loss, and it can be followed across lineages.

Several limitations should be kept in mind. (1) The reconstructions contain modelling artifacts: reversible reactions split into two irreversible ones produce two-species cycles, and demand or sink reactions create outflows that are not physiological. (2) Proteins appear as metabolites only where the reconstruction makes them explicit, so the list of carrier circuits reflects curation as much as biology. Accordingly, the K-12 series (Figure 1) is a series of reconstructions, not an evolutionary series. (3) A Hasse path between organizations is not a phylogeny. (4) In both converted Salmonella models (STM_v1_0, iYS1720), Fe3+ can enter the cytosol only through the siderophore route, which is incomplete. These models therefore do not grow on any medium, and we treat this as a gap of the conversion rather than as biology. (5) The pathotype assignment used in `summarize.py` was made from strain identities. It must be checked against Monk et al. (2013, PNAS 110:20338) before it is cited.

## Reproducibility

```
cd projects/Decomposition_Theorem/ecoli
python run_sweep.py --procs 6              # records: outputs/records/<model>__<medium>.json
python fba_check.py                         # LP growth check: outputs/fba_check.jsonl
python media_orgs.py iML1515                # O*(medium): outputs/media/iML1515.json
python seeds.py iML1515 glc_aer --orders 30 [--with-carriers]
python blocked_biomass.py iSF_1195 glc_aer
python fig_k12.py; python fig_media_hasse.py iML1515 --cytosol; python summarize.py
```
