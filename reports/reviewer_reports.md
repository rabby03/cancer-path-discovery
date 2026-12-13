# Independent reviewer reports — Computers in Biology and Medicine submission

Simulated independent reviews (Prompt 10) based on the manuscript in
`submission/elsevier/main.tex`, the repository, datasets, supplementary files and
experiment logs as of 2026-12-13. Numbers below were recomputed from stored files
(see `reports/research_readiness.md`, `reports/dataset_audit.md`).

---

## Reviewer 1 — Computational biology & bioinformatics

**Summary.** The authors annotate 8,686 candidate molecular paths between 15 driver
genes in a STRING/Reactome/NCBI graph and benchmark a relation-aware Path GNN.
The dataset engineering is substantial and the provenance effort (per-path sources,
309/309 edge-level PubMed support) is above average. However, the biological claims
must be sharply limited, and several data-generation biases are not yet adequately
controlled.

**Major concerns**
1. *Negative class construction.* Hop-4 paths are 100% negative (424/424) and hop-1
   paths are 71% negative, because negatives were collected at lengths 3–4 to balance
   classes. Path length is a model input, so length alone leaks class information for
   hop-4. The manuscript must quantify this (it now does in Fig. 2/limitations) and
   ideally report a length-matched sensitivity analysis.
2. *Pathway-count disparity.* Positive paths average 15.9 Reactome pathways vs 1.9 for
   negatives. Combined with Reactome-derived labelling, the Reactome ablation gap
   largely measures circularity, as the authors acknowledge — but the abstract still
   foregrounds "removing Reactome hurt most" without the circularity caveat adjacent.
3. *Complete-path support.* Per-edge literature support for 309 paths does not establish
   complete-path mechanisms, and the remaining 8,377 paths have database provenance
   only. The text mostly handles this correctly; the case studies must avoid implying
   validated mechanisms.
4. *Candidate-set bias.* The 50/pair shortest-first cap saturates for every pair in a
   dense graph; the candidate set is a biased sample. The new stratified sampler is a
   step, but the analysed dataset still comes from the biased generator. This needs
   explicit quantification (per-pair saturation is reported; length bias is now shown).
5. *No cancer-type context.* "Pan-cancer" framing is inappropriate for paths attached to
   no cancer type; the title change helps, but endpoints being canonical drivers does
   not make a specific path pan-cancer.

**Minor concerns.** Reactome Analysis Service fallback memberships are much broader
(e.g. TP53) and should be flagged per-gene where used. STRING physical vs functional
edges are pooled in places. Seed roles are supplied/unreviewed labels — state this
where endpoint selection is described (currently in limitations/data dictionary).

**Recommendation:** Major revision.

## Reviewer 2 — Graph ML / machine learning

**Major concerns**
1. *Flat baselines match the GNN.* Random forest (0.941 ± 0.002), gradient boosting
   (0.940) and MLP (0.938 ± 0.003) five-seed balanced accuracy meet or exceed the
   Path GNN five-seed mean (0.932 ± 0.004) on identical splits/features. The central
   ML claim must therefore be reframed: the contribution is the structured model +
   reproducible benchmark, not superior accuracy. Any remaining "ranking first"
   language (single-seed table) must be qualified wherever it appears.
2. *Split guarantee is narrow.* Source genes are disjoint, but target genes overlap
   (8–11 genes) and 122–165 genes overall appear in multiple splits; intermediates
   leak by design. Strict modes are unavailable (1 component). This is honestly
   reported now, but the abstract should not imply gene-disjoint generalisation.
3. *Transductive features.* Degree/mean-score graph statistics are computed on the
   full graph pre-split — a mild but real leakage channel that survives even strict
   splits. Must be listed as a limitation (it is, in the audit; ensure it is in the
   manuscript limitations, not only the repository audit).
4. *Ablations incomplete.* Only `no_gene_metadata` has five-seed confirmation;
   no_string/no_reactome/no_relation are single-run, and ablations were retrained at
   a 35-epoch default in the evaluation script unless overridden (the stored run used
   250 — provenance should be stated per ablation entry). New masks (edge evidence,
   path context, message passing) were implemented after the main run; their
   single-seed screen should be reported or the claims narrowed.
5. *Calibration is post-hoc.* ECE 0.021 on stored test probabilities is computed
   post-hoc (good to report), but no calibration method is part of the model; MC-dropout
   std is uncalibrated and its error-prediction quality is unmeasured. Claims about
   "confidence" must stay minimal.
6. *No ranking evaluation.* For a path-discovery task, binary classification metrics
   alone are insufficient; ranking metrics within endpoint pairs (Recall@k, NDCG)
   should be added using the exported rankings.

**Minor concerns.** Checkpoint has no optimizer state (no resume) and is loaded with
`weights_only=False`; early-stopping uses class-weighted validation loss (state it);
`no_relation` at predict time on a relation-specific checkpoint is a silent no-op
(documented in audit — ensure the ablation protocol excludes that misuse).

**Recommendation:** Major revision (reframe ML contribution; complete ablations).

## Reviewer 3 — Biomedical evidence validation & methodology

**Major concerns**
1. *Labels are rule-derived, not expert-curated ground truth.* 8,377/8,686 labels are
   database-source-backed (STRING/Reactome/NCBI rule), and negatives are defined by
   absence of disease-pathway/hallmark evidence in that rule. The manuscript now
   states label 0 = "no established cancer-association evidence", which is correct
   and essential; ensure no causal/biological-irrelevance language remains anywhere.
2. *Independent validation is not yet demonstrated.* A protocol exists and a sampled
   fresh-PubMed annotation of database-backed test paths was launched, but at review
   time its decided-case results were not yet in the manuscript, it is a single
   automated pass with no second reviewer (no kappa), and complete-path-in-context
   support is not assessed. The abstract's mention of the protocol must not be read
   as validation performed. Either complete it (with counts) or move it to future work.
3. *Edge vs complete-path literature support* is distinguished in the revision — good —
   but the 309 "fully edge-supported" paths still rely on sentence co-mention, much of
   it from reviews; the fraction with a single paper naming ≥3 path genes (strong
   support) should be reported.
4. *Reproducibility is strong but incomplete.* Seeds, configs, manifests and hashes are
   recorded; however the checkpoint cannot resume training, enrichment caches have no
   invalidation fingerprint, and re-running live enrichment today would not reproduce
   the 2026-12-11 snapshot exactly (hashes pin the reported version — state this).
5. *Statistics.* Five seeds on one fixed split quantify optimisation variance only,
   not split variance; confidence intervals across paths (bootstrap) would be more
   informative than seed s.d. alone. Majority-baseline reporting is now corrected
   (train-prevalence 0.338 vs oracle 0.663) — verify the same correction appears in
   every table/figure caption.

**Minor concerns.** PubMed abstract excerpts in supplementary files should carry a
redistribution note. Data availability still lacks a repository DOI at submission.

**Recommendation:** Major revision.

---

## Consolidated decision

**Major revision needed — not yet suitable for submission.**

### Potential rejection reasons if submitted as-is
1. Flat-feature baselines ≥ Path GNN without reframing the contribution.
2. Circularity: Reactome/STRING-derived labels evaluated with the same features,
   with hop-4 length leakage in the negative class.
3. Independent validation claimed by implication (protocol) without decided-case results.
4. Placeholder author identity / repository DOI.

### Required experiments / revisions before submission (prioritized)
1. Insert completed independent-validation results (decided counts + model agreement) or remove numeric implication; add second-reviewer spot-check if available.
2. Complete/ report the new ablation screen (no_edge_evidence, no_path_context, no_message_passing, no_gene_role); run remaining ablations multi-seed or narrow claims.
3. Length-matched sensitivity analysis (e.g. evaluate on hops 2–3 only) to bound hop-4 leakage.
4. Add ranking metrics (path Recall@k/NDCG within endpoint pairs) from exported rankings.
5. State transductive graph-statistics limitation in the manuscript (not only the audit).
6. Fill author/DOI placeholders; confirm no-conflict/no-funding statements; verify graphical abstract resolution.

### What is already strong
Verified dataset infrastructure (8,686/8,686 paths pass structural audit; 309/309
edge-supported), honest five-seed reporting, corrected baselines and calibration,
complete provenance files, and limitations that mostly match the evidence.
