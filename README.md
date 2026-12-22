# Ptarmigan_fungi

Seasonal restructuring of the willow ptarmigan (*Lagopus lagopus*) dung mycobiome: an ITS2
metabarcoding study.

<!-- Daniel: edit this paragraph -->
Fungal ITS2 metabarcoding of willow ptarmigan droppings collected at Lifjellet (Lierne, Norway)
in winter (March) and summer (June) of 2022, 2023 and 2024 (52 droppings after quality
filtering). The analyses test three preregistered hypotheses (seasonal turnover in composition
(H1), seasonal and diet-linked alpha diversity (H2), and plant–fungus covariation on the
diet-matched subset (H3)) and one exploratory aim: unidentified "dark" taxa (E1).

## Supplementary appendix

**Read it online: <https://ssangulo.github.io/Ptarmigan_fungi/>**

<img src="Supplementary/appendix_qr.png" alt="QR code linking to the online appendix" width="110">

The appendix holds the methods detail, every supplementary table and figure, and the code
behind each one (in collapsible blocks). Its source is
[`Supplementary/Supplementary_Appendix.qmd`](Supplementary/Supplementary_Appendix.qmd).

## Main-text figures

Click a thumbnail for the full-resolution PNG. Vector PDFs (Figures 2–5) and 600-dpi JPGs sit next to it in
[`Supplementary/figures/main/`](Supplementary/figures/main/). The code that builds Figures 2–5
is in appendix Section 9; the Figure 1 map is built by [`Scripts/fig1_site_map.R`](Scripts/fig1_site_map.R).

| | Figure | Appendix |
|---|---|---|
| <a href="Supplementary/figures/main/Fig1_study_site.png"><img src="Supplementary/figures/main/Fig1_study_site.png" width="240"></a> | **Figure 1.** Study site and seasonal diet (A: sampling map, built by [`fig1_site_map.R`](Scripts/fig1_site_map.R); B: schematic) | §9 (unnumbered, first) |
| <a href="Supplementary/figures/main/Fig2_composition_function.png"><img src="Supplementary/figures/main/Fig2_composition_function.png" width="240"></a> | **Figure 2.** Composition and function of the dung mycobiome | §9.1 |
| <a href="Supplementary/figures/main/Fig3_hmsc_season_niche.png"><img src="Supplementary/figures/main/Fig3_hmsc_season_niche.png" width="240"></a> | **Figure 3.** Seasonal niche across OTUs, lineages and guilds (HMSC) | §9.2 |
| <a href="Supplementary/figures/main/Fig4_dark_taxa_SH.png"><img src="Supplementary/figures/main/Fig4_dark_taxa_SH.png" width="240"></a> | **Figure 4.** Dark, largely novel lineages dominate winter dung (E1) | §9.3 |
| <a href="Supplementary/figures/main/Fig5_richness_evenness_crossover.png"><img src="Supplementary/figures/main/Fig5_richness_evenness_crossover.png" width="240"></a> | **Figure 5.** Pooled versus per-dropping diversity (H2) | §9.4 |

## Where to find what

| Folder | What it holds |
|---|---|
| [`Scripts/`](Scripts/) | The analysis pipeline, numbered in run order, plus the unnumbered Figure 1 map script (table below). |
| [`Supplementary/`](Supplementary/) | Appendix source (`.qmd`), the figures and tables it shows, and its build and publish helpers. See its [README](Supplementary/README.md). |
| [`Supplementary/figures/main/`](Supplementary/figures/main/) | Main-text Figures 1–5. |
| [`Supplementary/figures/`](Supplementary/figures/), [`Supplementary/tables/`](Supplementary/tables/) | Supplementary figures (PNG) and result tables (CSV). |
| [`model_development/`](model_development/) | Two model-checking studies that led to the current H2/H3 (brms) and HMSC models. The appendix cites them. |
| [`repro/`](repro/) | Reproducibility harness: regenerates every appendix table and figure and checks the numbers quoted in the text. See its [README](repro/README.md). |

### Pipeline scripts

| Script | Step |
|---|---|
| [`1_demultiplexing.R`](Scripts/1_demultiplexing.R) | Demultiplexing (sabre) and primer trimming (cutadapt) |
| [`2_DADA2_lulu.R`](Scripts/2_DADA2_lulu.R) | DADA2 (non-pooled) inference, LULU curation, negative-control decontamination, phyloseq objects |
| [`3_taxonomic_assignment.R`](Scripts/3_taxonomic_assignment.R) | UNITE naive-Bayes taxonomy (minBoot 80) |
| [`4_data_prep.R`](Scripts/4_data_prep.R) | Non-fungal removal, depth filter, PCR-replicate collapsing: builds the analysis objects |
| [`5_community_composition.R`](Scripts/5_community_composition.R) | Exploratory ordinations and taxonomic bar plots; the appendix versions (§3.1, §4) are built in the `.qmd` |
| [`6_diversity_analyses.R`](Scripts/6_diversity_analyses.R) | Hill-number diversity (H2), the diet-richness model (H2) and plant–fungus covariation (H3) (appendix §5, §6) |
| [`7_gllvm.R`](Scripts/7_gllvm.R) | GLLVM: per-OTU seasonal responses (H1) and the H3 cross-check (appendix §5a, §6.2a; documentation build only) |
| [`8_functional_guilds.R`](Scripts/8_functional_guilds.R) | FUNGuild functional guilds by season (appendix §7) |
| [`9_setup_sh_matching.sh`](Scripts/9_setup_sh_matching.sh), [`9_dark_taxa_SH_matching.R`](Scripts/9_dark_taxa_SH_matching.R) | UNITE Species Hypothesis matching of dark taxa (E1, appendix §3.4) |
| [`10a_phylogenetic_tree.R`](Scripts/10a_phylogenetic_tree.R) | Maximum-likelihood ITS2 tree of the OTUs; run before `10_hmsc.R`, which reads it (appendix §8.5) |
| [`10_hmsc.R`](Scripts/10_hmsc.R) | HMSC joint species distribution model (appendix §8) |
| [`fig1_site_map.R`](Scripts/fig1_site_map.R) | Unnumbered, outside the pipeline: Figure 1A study-site map (sampling locations on Kartverket topographic map and hillshade, Fennoscandia inset) |

## Reproducing the analyses

- **Environment:** R 4.3.3 in a conda environment (`r_env`). Each script's header lists the
  packages it uses. The appendix is rendered with Quarto 1.9.
- **Data:** the raw reads and the large intermediate objects (`eco_analysis.RData`, fitted
  models) are not stored in this repository. The scripts point at their location on the
  analysis server, and those paths need adjusting to run elsewhere. Scripts 5–10 can redirect
  their outputs through environment variables (`S5_OUT_ROOT` … `HMSC_OUT_ROOT`; see each
  script's header).
- **Render the appendix:**

  ```bash
  cd Supplementary
  quarto render Supplementary_Appendix.qmd --to html                       # submission version
  quarto render Supplementary_Appendix.qmd --to html --profile docs \
    --output Appendix_documentation.html                                   # full documentation version
  ```

- **Check reproducibility:** `Rscript repro/check_numbers.R` tests the numbers quoted in the appendix
  against the committed tables and needs only this repository. `./repro/run_repro.sh cached`
  regenerates the appendix tables and figures on the analysis server and compares them with the
  committed copies. See [`repro/README.md`](repro/README.md).

## Data availability

Sequence data: ENA accession *(to be assigned)*.

## Licence

Code (`Scripts/`, `model_development/`, `repro/` and the R/shell helpers in `Supplementary/`)
is released under the [MIT licence](LICENSE). The appendix text, figures and tables are released
under [CC BY 4.0](LICENSE-content.md).

## Citation

*(Manuscript in preparation; citation to be added.)*
