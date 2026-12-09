# qpWave / qpAdm for modern Iranian sub-populations

```bash
cd /scratch/nme3923/IranGen/modern_anc_unfilt_PLUS54/merged_datasets/ancient_modern_all/qpWave-Adm
git pull
bash setup_admixtools.sh          # once, on a LOGIN node (needs internet): installs ADMIXTOOLS 2 into the glimpse2 env
sbatch run_qpwave_qpadm.sh        # the whole analysis; results -> ../qpwave_qpadm_out/
```

Run settings are environment variables (`MAX_SOURCES=4 PTHRESH=0.01 sbatch --export=ALL run_qpwave_qpadm.sh`):
`BED_PREFIX` (default `all_anc_mod.run3`, all SNPs; `all_anc_mod.run3.LDpruned` also works), `PTHRESH` (0.05),
`MIN_SOURCES` (2), `MAX_SOURCES` (3), `MIN_WEIGHT` (0.05), `TOP_N` (3), `WEIGHT_TOL` (0), `FORCE_F2` (0), `DESIGN` (default | narasimhan | distal | ancient_iran_distal | per_target), `TARGETS` (modern | config),
`RUN_EXPLORE` (1), `CONDA_ENV`, `DATA_DIR`, `OUTDIR`.

## Pipeline
| step | script | what |
|---|---|---|
| 0 | `scripts/explore_admixture_pca.py` + `plot_admixture_pca.R` | **hypothesis generation** from unsupervised ADMIXTURE (K=8) + PCA: component labels, what each target carries, is every component covered by the candidate pool, does the right set span the components. Never feeds qpAdm. |
| 1 | `scripts/make_pops.py` | joins `fam_meta/sample_meta.tsv` to the fam; writes a copy of the fam with **FID = population** (bed/bim symlinked, never modified) |
| 2 | `scripts/qpwave_qpadm.R` | `extract_f2` (cached) -> **qpWave** between targets -> **qpWave screen of source sets** -> **qpAdm rotation** -> selection -> weights ± SE -> leave-one-right-out check |
| 3 | `scripts/plot_qpadm.R` | best-model bars, top-N competing models, qpWave heat map |

**Targets** (68 modern Iranians, from the Ward clustering): `Mod_Zoroastrian` (6), `Mod_Turk` (1; not Turk_Azeri),
`Mod_Jewish_branch` (10 = 7 Jewish + IGP_57, IGP_19, IGP_25), `Mod_Armenian_Assyrian` (5 = Armenian, Assyrian, Assyrian_Armenian),
`Mod_Central_Iranian` (46 = everyone else, incl. Fars_Jewish IGP_16). The 2 `Iranian:LP6005…` samples have no cluster and are ignored.

**Sources / right set** live in `config/pop_pools.tsv` (edit freely):
* `right_base` = always RIGHT, never a source: Mbuti, Papuan, Karitiana, Onge, Chukchi (deep outgroups, o9a-style) +
  **WHG and EEHG** (regional discriminators that help separate CHG-like/Iran_N ancestry from Anatolia_N ancestry).
* `pool` = 14 rotating candidates: Iran_N (= Ganj_Dareh_N, the only Iranian source), Anatolia_N, Anatolia_ChL_BA, Levant_N, Natufian,
  Armenia_N, Armenia_EBA, Armenia_LBA_IA, Steppe_EMBA, Steppe_MLBA, Turan_N, BMAC, South_Asia_BA, **East_Asia_Han**.
  For every model, pool populations not used on the LEFT are moved to the RIGHT ("rotating" qpAdm, Harney et al. 2021).
* `ignore` = Iran_ChL, Iran_BA_SE, Iran_BIA_NW (post-Neolithic Iranians): removed completely, on purpose, because they are so close to modern
  Iranians that they give 1-source fits. Set a group's role back to `pool` to use it.
* East_Asia_Han is a candidate (not a fixed outgroup) because step 0 showed the Turk sample carries ~13% of the East Asian component (K6)
  and nothing else in the pool carries it; a fixed right population that is the source would absorb that ancestry.

**Source selection** = (i) qpWave on every candidate source set: the rank k-2 hypothesis must be *rejected*, otherwise the sources are not
distinguishable and the set is dropped; (ii) qpAdm on the survivors; (iii) a model is *feasible* if p >= `PTHRESH` **and every weight is in
[`MIN_WEIGHT`, 1]**; (iv) only models with >= `MIN_SOURCES` sources can be selected; the best is the one with the **fewest sources, then highest p**.
`MIN_WEIGHT` stops a near-clade fit from being "improved" into a 2-way model by a negligible second source.
1-source fits are not selected but are listed in `qpadm_one_source_fits.tsv` (they mean "indistinguishable from X", which is itself a result).
If nothing fits, the best-p model is reported and flagged `NO_FIT_...`.

## Using ADMIXTURE / PCA together with qpWave / qpAdm: the rules
ADMIXTURE and PCA are **discovery** tools; qpWave/qpAdm are **hypothesis tests**. To keep the tests valid:
1. **Hypotheses only.** ADMIXTURE/PCA are used to propose candidate sources and to sanity-check the design. Q-fractions or PC positions are never
   inputs to qpAdm and never reported as ancestry proportions; only qpAdm weights ± SE and p-values are results.
2. **Components are not populations.** A component is a drifted cluster; K is arbitrary; ADMIXTURE cannot tell admixture from shared drift, and
   similar Q profiles do not prove a shared source (at K=8, Natufian and Levant_N are 0.077 apart in Q space; the qpWave screen decides, not Q).
3. **Freeze the design before looking at qpAdm output.** The pool and right set are in git (`config/pop_pools.tsv`); every run saves the
   exact file used plus the git commit (`pop_pools.used.tsv`, `run_info.txt`). Changing the pool after seeing results is a new analysis: report
   how many models were tried (`qpadm_all_models.tsv`) and why the pool changed. Do not tune the right set until a model fits.
4. **The right set must be differentially related to the sources.** Step 0 lists components with no carrier in the fixed right set
   (K5, the Iran_N/Turan component, is represented only through rotation, so Iran_N, Turan_N and BMAC must not all be on the left).
5. **Targets defined from the same data.** The target groups come from clustering the same samples; qpAdm p-values do not account for
   that, so treat groupings as descriptive, and note `Mod_Turk` is a single genome.
6. **Multiple testing.** Hundreds of models per target are tested at p >= 0.05 without correction; read the top-N alternatives,
   the leave-one-right-out table and source frequencies, not just the best model.

## Trying larger models (4- and 5-way)
```bash
# keep the f2 cache from the first run (the recompute is the slow part) but write results to a new folder
F2DIR=$DATA/qpwave_qpadm_out/f2_blocks OUTDIR=$DATA/qpwave_qpadm_out_max5 MAX_SOURCES=5 sbatch --export=ALL run_qpwave_qpadm.sh
```
One run with `MAX_SOURCES=5` covers 1- to 5-way models (14 candidates -> 3,472 source sets). The selection rule still prefers the
fewest sources, so look at `qpadm_best_by_size.tsv` (best model at each size per target) to compare 3-, 4- and 5-way fits.
Caution: every extra source (a) adds flexibility, so a model can fit simply because it has more freedom, and (b) removes a pool population
from the RIGHT set, which lowers the power to reject. Prefer the smallest size that fits, require every weight >= `MIN_WEIGHT`,
check the leave-one-right-out table, and treat a 5-way "fit" with wide SEs as weak evidence.

## Narasimhan-style design (opt-in): `DESIGN=narasimhan`
Source: Narasimhan et al. 2019, *Science* 365, eaat7487, Supplementary Materials S4.2-S4.3 ("Distal" and "Proximal" modeling).
```bash
DESIGN=narasimhan sbatch --export=ALL run_qpwave_qpadm.sh      # results -> qpwave_qpadm_out_narasimhan/ (the default design is untouched)
```
| | default design (`pop_pools.tsv`) | Narasimhan-style (`pop_pools_narasimhan.tsv`) |
|---|---|---|
| RIGHT set | 7 fixed deep outgroups + every candidate not on the left (~17-21 populations, many closely related) | **8 fixed pre-Copper-Age populations** (paper's `RightAll`): Mbuti, EEHG, WSHG, PPN (Levant PPNB), WHG, Anatolia_N, Iran_N, Chukchi |
| candidate sources | rotate between left and right | **never** rotate: proximal Chalcolithic/Bronze Age groups only (Iran_ChL, Iran_BA_SE, Turan_N, BMAC, Anatolia_ChL_BA, Armenia_*, Steppe_*, South_Asia_BA, East_Asia_Han) |
| accept a model if | p >= 0.05 and weights >= `MIN_WEIGHT` | **p >= 0.01** and every weight **+-2 SE inside [0,1]** |
| sources | 1-5 (>= `MIN_SOURCES`) | up to **3** (`MIN_SOURCES=2` kept) |
| competition | implicit (rotation) | **model competition**: a competitor's extra sources are added to the right set and the model is re-tested; `eliminated` / `contested` / `winner` in `qpadm_all_models.tsv` |

Why this matters here: the paper notes that estimating the f4 covariance with many (>25) correlated outgroups becomes unreliable and underpowered,
and that many proximal sources "contain the necessary ancestry ingredients", so many models fit unless the right set is small and distal.
The rotating design puts closely related proximal groups (for example Armenia_EBA and Armenia_LBA_IA) on the right together, which can make large
groups such as Central_Iranian (n=46) fail every model. The paper also: removes 1st/2nd-degree relatives, keeps sites with >= 2 individuals, labels
outliers with a qpAdm homogeneity test, and excludes singletons from primary analyses. Substitutions forced by this dataset: Ethiopia_4500BP -> Mbuti,
ESHG (Lake Baikal) -> Chukchi (n=1), WSHG is 1 genome (3 in the paper). Iran_ChL and Iran_BA_SE (the paper's Hajji_Firuz_C, Tepe_Hissar_C,
Shahr_I_Sokhta_BA1) are sources in this design even though the default design leaves them out; Iron Age Iranians stay out.
Sensitivity variant `config/pop_pools_narasimhan_deepright.tsv` = the same plus Onge, Papuan and Karitiana on the right (run with
`DESIGN=narasimhan POOLS_FILE=$PWD/config/pop_pools_narasimhan_deepright.tsv OUTDIR=<new folder>`); it tests whether the Han weights are an artefact of the small right set.
Env switches (set by `DESIGN`, overridable): `ROTATE`, `CI_Z`, `COMPETE`, `COMPETE_MAX`, `POOLS_FILE`, `PTHRESH`, `MAX_SOURCES`, `MIN_WEIGHT`.

## Distal design (opt-in): `DESIGN=distal`
Source: Narasimhan et al. 2019 SM S4.2.4. Each modern group is modelled as a mixture of **ancient pre-Copper-Age ancestry components**, not of nearby Bronze Age groups.
Pool (rotated between left and right, the paper's `RightDistal` procedure): Anatolia_N, Iran_N (Ganj_Dareh), WHG, EEHG, WSHG (1 genome), Onge (AASI proxy), East_Asia_Han (ESHG proxy),
PPN (Levant, JOR_PPNB + JOR_PPNC), Natufian. Fixed outgroups: Mbuti (for Ethiopia_4500BP), Papuan, Karitiana (ANE-related stand-in), Chukchi. Acceptance: p >= 0.01 and every
weight +-2 SE inside [0,1]; up to 4 sources (`MAX_SOURCES=5` allowed; the paper finds Bronze Age and later groups often need >= 4).
```bash
DESIGN=distal NCORES=4 MAXMEM_MB=8000 nohup bash run_qpwave_qpadm.sh > qpwave_distal.log 2>&1 &    # results -> qpwave_qpadm_out_distal/
```
Differences from the paper: no Upper Paleolithic outgroups (Ust_Ishim, Tianyuan, ANE/MA1, Villabruna) exist in this dataset, so the right set is weaker and ANE-related ancestry cannot be
separated cleanly; Lake Baikal ESHG is replaced by modern Han; WSHG and Onge are small groups. Motala_HG is left out (a WHG + EEHG mixture; add it in `config/pop_pools_distal.tsv` to try).
The homogeneity step is off by default here (4 fixed outgroups give it little power); use the paper-style run's homogeneity results.

## Excel workbook of every model (rejected and failed ones included)
Every run writes `<outdir>/all_qpadm_models.xlsx` (for `per_target`: in the top results folder). Sheets: `Summary` (per target: source sets screened, models run, counts by status),
`All_models` (every target x source-set fit with p, status, a plain-language reason, named weights), `qpWave_screen` (all candidate source sets, including those dropped before qpAdm),
`Best_by_size`, `Selected_models`, `One_source_fits`, and a `README` sheet. To build it for an existing results folder:
```bash
python3 scripts/make_models_xlsx.py --outdir <results dir>        # per_target: the top folder; PTHRESH=0.01 python3 ... to match the run's threshold in the 'why' column
```
It needs only Python (uses openpyxl if present, otherwise a built-in writer without colours or filters).

## Every target group as its own qpAdm design: `DESIGN=per_target`
Instead of one pool / right set / source screen shared by all groups, each modern group has its own design file `config/per_target/<target>.tsv`
(same format as the pools files, plus optional `#! KEY=VALUE` lines for PTHRESH, MAX_SOURCES, MIN_SOURCES, MIN_WEIGHT, CI_Z, ROTATE, COMPETE, COMPETE_MAX, TOP_N).
For each group the pipeline runs its **own qpWave source screen (against that group's own right set), its own qpAdm rotation and its own selection**; the between-group
qpWave clade test is not part of this design because there is no common right set (run the default design for it).
```bash
DESIGN=per_target sbatch --cpus-per-task=4 --mem=24G --time=04:00:00 --export=ALL run_qpwave_qpadm.sh      # results -> qpwave_qpadm_out_per_target/
```
Outputs: `by_target/<target>/` (full tables + `qpadm.log` per group) and `combined/` (merged tables + `qpadm_best_models.png`). Edit a file in `config/per_target/` to change one group's design.
- **Shipped designs.** Rule fixed before qpAdm was run, from the ADMIXTURE K=8 group means (hypothesis generation only): Onge stays a candidate source for a group only if K1 (South Asian)
  is >= 0.03 in it, and Han only if K6 (East Asian) is >= 0.03; otherwise that population moves to the group's fixed right set as an outgroup (as AHG and Han are outgroups in the paper).
  Natufian is excluded as a source in every group (and is not used as an outgroup either). Steppe_EMBA and Steppe_MLBA (Srubnaya included) are candidates in every group (K3 EEHG/steppe >= 0.03 everywhere); they are not pre-Copper-Age and Steppe_MLBA is itself EEHG + Iran_N + Anatolia_N, so the design is mixed-depth and the qpWave screen may drop sets that are not independent. For the Jewish-related group only, Natufian is a fixed RIGHT outgroup (Almarri-style: PPN is the Levantine source, its close relative Natufian the baseline); delete that one row in `config/per_target/Mod_Jewish_branch.tsv` to compare with the plain design. Result: Central Iranian and Turk have 10 candidates; Zoroastrian 9 (Han on the right); Jewish-related and Armenian/Assyrian 8 (Onge and Han on the right).
- **One shared f2 extraction** (union of all designs, `maxmiss = 0`), so every group is computed on the same SNPs and the cache is built once.
- **Caveats.** Choosing a group's pool from ADMIXTURE is a data-informed choice (a forking path); report it, and run the shared `distal` design as the sensitivity check. Per-group right sets
  differ, so p-values and weights are not strictly comparable between groups (Narasimhan et al. report final statistics against one common set for the same reason).

## Steppe sources instead of / next to EEHG (opt-in): `config/pop_pools_distal_steppe.tsv`
The plain distal pool has EEHG as its only EHG-related source. This variant adds `Steppe_EMBA` (Western_Steppe_EMBA, Yamnaya) and `Steppe_MLBA`
(Western_Steppe_MLBA + Srubnaya, n=2, pooled because its ADMIXTURE profile equals the larger group's) to the rotated pool, so the data choose
between EEHG and a steppe population. These are not pre-Copper-Age and `Steppe_MLBA` is itself EEHG + Iran_N + Anatolia_N, so treat it as a mixed-depth
sensitivity check, compare it with the plain distal run and never merge the two.
```bash
DESIGN=distal POOLS_FILE=$PWD/config/pop_pools_distal_steppe.tsv OUTDIR=$DATA/qpwave_qpadm_out_distal_steppe sbatch --cpus-per-task=4 --mem=24G --time=02:00:00 --export=ALL run_qpwave_qpadm.sh
```

## Ancient Iranians as targets (opt-in): `DESIGN=ancient_iran_distal`
Models the ancient Iranians in the dataset (Chalcolithic, Bronze Age, Iron Age) with the distal design, which is how Narasimhan et al. 2019 model ancient Copper Age and later populations.
Targets come from the config file (`--targets config`, role `target`), grouped by site and period: Iran_ChL_HajjiFiruz (3), Iran_ChL_TepeHissar (7), Iran_BA_ShahrISokhta_BA1 (4),
Iran_BA_ShahrISokhta_IRN (4), Iran_BA_Hasanlu (3), Iran_IA_Hasanlu (17), Iran_BIA_DinkhaTepe_A (6), Iran_BIA_DinkhaTepe_B (8); two singletons (IRN_HajjiFiruz_BA, IRN_HajjiFiruz_IA) are excluded.
Sources, outgroups and criteria are those of the distal design (`config/pop_pools_ancient_iran_distal.tsv`).
```bash
DESIGN=ancient_iran_distal sbatch --cpus-per-task=4 --mem=24G --time=02:00:00 --export=ALL run_qpwave_qpadm.sh     # results -> qpwave_qpadm_out_ancient_iran_distal/
```
Checks against the paper: western Iran (Hajji Firuz) should need two sources (Iranian-farmer-related + Anatolian-farmer-related); eastern Iran (Tepe Hissar, Shahr-i-Sokhta) should show less Anatolian and an extra
WSHG-related source; Shahr-i-Sokhta is reported to contain a main cluster with ~20% Anatolian-farmer-related ancestry and Indus-Periphery-like individuals with ~0% Anatolian and AASI (Onge here).
Limits: groups of 3-8 individuals, imputed diploid targets, heterogeneous groups (Tepe Hissar spans ~3640-2640 BCE; Hasanlu Bronze Age pools three single individuals), and no homogeneity step by default.

## Homogeneity QC of the pooled groups (step 2b, on by default; `RUN_HOMOGENEITY=0` skips it)
Pooled sources (e.g. Armenia_LBA_IA, 86 individuals) and target groups must be internally consistent, otherwise "one source" is really a mixture of
different populations. `scripts/homogeneity_test.R` splits each target/pool group into **sub-labels (published label x sampling region)** and runs
**qpWave rank 0 between every pair of sub-labels** against the design's fixed right set; this is the same logic as Narasimhan et al. 2019 SM S3.1
(individuals of a site tested against each other with `RightAll`). Output in `<out>/homogeneity/`: `homogeneity_by_group.tsv`
(fraction of pairs rejected at p < 0.01; about 1% is expected by chance), `homogeneity_by_sublabel.tsv` (sub-labels rejected against >= 50% of their group = outlier
candidates), `homogeneity_pairs.tsv`, `homogeneity_heatmaps.png`.
Limits: group-level, not individual-level outlier detection; single-individual sub-labels have little power; a group with one sub-label cannot be tested
(for example BMAC, Han, the Turk and the Zoroastrians); power depends on the right set (higher with the paper-style set than with the default design).
Validation on simulated data: homogeneous groups gave 5 of 290 pairs rejected (1.7%), and three deliberately lumped distinct groups were rejected in 3 of 3 pairs.
This test did not exist when the first results were produced, so those results were obtained without it.

## PSMC plot (unrelated to the qpAdm pipeline)
`Rscript scripts/plot_psmc.R psmc figures [g=25] [mu=2.5e-8] [s=100] [iter=20] [xmin=1e3] [xmax=1e5]` reads iteration 20 (the `psmc_plot.pl` default; the runs used `-N25`) of every `psmc/*.psmc`, drops the final tied interval group like `psmc_plot.pl`, rescales as it does
(`N0 = theta0 / (4 mu s)`, years = `2 N0 t g`), assigns each sample to one of the five target groups through `scripts/make_pops.py`, and writes
`figures/psmc_by_subpopulation.png|pdf` (thin lines = individuals, thick lines = group median) plus the curves as TSV.
The script also writes `figures/psmc_by_subpopulation_loglog.png|pdf` (log-log, group medians) for side-by-side comparison with published panels.
**Input check:** all 72 files analysed exactly the same 6,741,078 100-bp bins (674 Mb, about a quarter of a genome) and only 1.5-1.95% of bins are heterozygous, so the PSMC inputs
use one shared mask (confirmed as the cause by the data owner) that covers only ~1/4 of the genome and under-represents heterozygosity. Comparisons BETWEEN the Iranian groups are fair (same mask, same pipeline);
absolute Ne and time scales are not comparable with published PSMC curves, which use genome-wide per-individual callable masks.
Defaults are those of `psmc_plot.pl` (g=25, mu=2.5e-8, s=100); the numbers were checked against the original script. The present-day scale is then N0 ~ 700, far below typical human
values, so the bin size used for the .psmcfa files, the mutation rate, or strict heterozygote calling may differ from these defaults; the curve shapes do not change, only the axes.

## Outputs (`qpwave_qpadm_out/`)
`explore/` (ADMIXTURE/PCA: `admixture_group_profiles.png`, `pca_targets_vs_candidates.png`, `admixture_component_coverage.tsv`,
`admixture_pca_candidate_screen.tsv`, `admixture_pool_redundancy.tsv`, …) · `qpwave_targets_pairwise.tsv|png` · `qpwave_targets_joint_rank.tsv` ·
`qpwave_source_screen.tsv` · `qpadm_all_models.tsv` · `qpadm_selected_models.tsv` (top-N, weights ± SE) · `qpadm_one_source_fits.tsv` ·
`qpadm_best_loo_right.tsv` · `qpadm_source_frequency_in_feasible_models.tsv` · `qpadm_feasible_models_by_size.tsv` · `qpadm_best_by_size.tsv` ·
`qpadm_best_models.pdf|png` · `qpadm_top_models.pdf|png` · `pop_pools.used.tsv` · `run_info.txt`.

## Caveats (read before interpreting)
* **Ancient genomes here are imputed diploid calls.** `extract_f2` is run with `adjust_pseudohaploid=FALSE`. Imputation pulls genotypes toward the
  reference panel and can shrink differences between ancient groups; treat results as exploratory and confirm key models on non-imputed data if possible.
* `Mod_Turk` is one genome; `Armenia_N` (2), `Natufian` (2), `South_Asia_BA` (2), `WHG` (2) are tiny.
* Even without the post-Neolithic Iranian groups, `Armenia_EBA` / `Armenia_LBA_IA` / `Armenia_N` are very close to several targets in ADMIXTURE
  space (Q-distance 0.06-0.10), which is why `MIN_SOURCES=2` and `MIN_WEIGHT` exist.
* Pooled ancient groups are heterogeneous (`Armenia_LBA_IA`, `Anatolia_ChL_BA`); change the pooling in `pop_pools.tsv`.
* No CHG, Ust_Ishim, Kostenki14 or MA1 genomes are in this dataset. Han is a southern East Asian proxy; northern alternatives (Buryat, Mongolian,
  Yakut) are listed in the config.
* `tests/simulate_plink.py` makes a fake diploid dataset with the same labels; it only checks that the plumbing runs.

References: Harney et al. 2021 *Genetics* (qpAdm user guide); Maier et al. 2023 *eLife* (ADMIXTOOLS 2); admixr rotation vignette;
Agranat-Tamir et al. 2020 *Cell* supplement (o9a right set).
