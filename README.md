# Protenix-v2 on Colab

Two Google Colab notebooks and a helper script for running [Protenix-v2](https://github.com/bytedance/Protenix)
(ByteDance, AlphaFold3-class) end-to-end on Colab, using the **ColabFold MSA server** so **no local
sequence databases** are needed. Built around protein–protein and effector–NLR / resistosome work,
but nothing here is plant-specific — it works for any complex Protenix can take.

Everything runs from forms (code is collapsed by default), predictions and the deduplicated MSA cache
persist to Google Drive, and outputs wire directly into **ipSAE** interface scoring, PAE export for
**ChimeraX**, multi-chain interface contact tables, and an interactive **MolView** model browser.

## Contents

| File | What it is |
| --- | --- |
| `protenix_v2_single.ipynb` | One complex at a time, with full per-model inspection (3D view, pLDDT, multi-chain contacts, PAE, ipSAE). |
| `protenix_v2_batch.ipynb`  | Many complexes in one pass, with aggregate tables (confidence, per-job seed means, ipSAE, interface contacts). |
| `make_protenix_batch.py`   | Generates Protenix batch-input JSON(s) from FASTA files for common screen designs. |

## Open in Colab

[![Single](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/amiralito/Protenix_Colab/blob/main/protenix_v2_single.ipynb) &nbsp;**single prediction**

[![Batch](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/amiralito/Protenix_Colab/blob/main/protenix_v2_batch.ipynb) &nbsp;**batch predictions**

## Requirements

- A Colab GPU runtime:
  - **T4 (16 GB):** monomers and small dimers (≈6 GB at 500 tokens).
  - **A100 (40 GB):** medium-to-large complexes (≈18 GB at 1000 tokens).
  - **A100 80 GB / H100 / RTX PRO 6000:** very large assemblies (≈67 GB at 2000 tokens).
  - *Token limit:* `protenix-v2` enforces a hard **2560-token** cap (`AssertionError` above 2560); switch `model_name` to `protenix_base_20250630_v1.0.0` (v1 architecture, 2025-06-30 cutoff) or crop domains for larger assemblies.
- Google Drive (optional but recommended — outputs, weights, and the SHA-1 MSA cache survive disconnects).
- Nothing to install locally; `pip install protenix`, `molview`, `gemmi`, and MSA queries are handled in the notebook.

### `protenix-v2` weights

ByteDance's upstream CDN returns HTTP 403 outside CN, and the HuggingFace mirror (`TMF001/protenix-v2-weights`)
requires authentication (HTTP 401 anonymously). Cell **3c** (and Cell **6** / **B2** automatically) look for
`protenix-v2.pt` in `WORK/weights/` (or a custom `weights_dir` / `v2_weights_path`) or download it using a
Colab secret named `HF_TOKEN` (key icon in Colab's left bar). If `protenix-v2.pt` cannot be found or
downloaded, inference automatically falls back to **`protenix_base_20250630_v1.0.0`** and records the model
actually used in `<run>/model_used.txt`.

---

## Single notebook — `protenix_v2_single.ipynb`

Predict and inspect one complex.

1. **1–3c** Setup: GPU check, install (`protenix`, `molview`, `gemmi`, automatic Blackwell cu128 torch), Drive + working directories, helpers, *(optional)* weight pre-fetch.
2. **4a–4d** Pick one input form: monomer, multimer (≤4 distinct chains), homomer (N copies), or protein + ligand (+ ion).
3. **5** Run settings: model, seeds, samples per seed, dtype, MSA mode, timeouts/retries.
4. **5b** *(optional)* Enable dense-PAE capture — run **before** cell 6.
5. **6** Deduplicated MSA (ColabFold server, cached by SHA-1) + inference.
6. **7** Rank predictions by `ranking_score`.
7. **8** **MolView** viewer — dropdowns to pick any model, colored by pLDDT, with its per-model scores.
8. **9 / 9b** Per-residue pLDDT + `chain_pair_iptm`; multi-chain interface contacts with cross-seed recurrence (+ CSV).
9. **9c / 9d** PAE export (ChimeraX/ipSAE `.npz` + heatmap, optional ColabFold `.json`) and ipSAE interface scores.
10. **10 / 10b** Zip & download the full run / dated archive.

## Batch notebook — `protenix_v2_batch.ipynb`

Predict and analyze many complexes; each unique protein sequence is MSA-searched **once** (cached by SHA-1 in
`MSA_DIR/_seqcache`) and reused across jobs, batches, and sessions.

1. **1–3c** Setup (same as above).
2. **5** Run settings.
3. **B1** Load a batch list (built with `make_protenix_batch.py`).
4. **B2-pre** *(optional)* Enable dense-PAE capture — run **before** B2.
5. **B2** Deduplicated MSA + inference over the whole batch.
6. **B3** Per-job summary (best sample by `ranking_score`, ranked by `ipTM` for multimers or `ranking_score` for monomers).
7. **B4** Master confidence table — every model in the batch + best-per-job CSV (consistent with B3).
8. **B5** PAE export — best per seed (ChimeraX/ipSAE `.npz` + per-token chain-boundary heatmap).
9. **B6** ipSAE interface scores (all chain pairs + `Type == max` best-per-job CSV, with staged pLDDT and chain-pair ipTM).
10. **B7** Per-job means across seeds — pTM / ipTM / ipSAE (`max` and directional `min`) mean ± std + clash count.
11. **B8** MolView viewer across all jobs.
12. **B9** Interface contacts across all chain pairs — one table per job + combined CSV.
13. **10 / 10b** Zip & download the full run / dated archive.

---

## `make_protenix_batch.py`

A Protenix input file is a top-level **list** of job dicts. This script builds that list from FASTA
files for common screen designs, then **B1** in the batch notebook loads it.

```bash
# one job per sequence (monomers)
python make_protenix_batch.py monomer   --fasta seqs.fasta -o batch_inputs

# homo-oligomer: each sequence as an N-mer (e.g. a hexameric resistosome cap)
python make_protenix_batch.py homomer   --fasta nlrs.fasta --copies 6 -o batch_inputs

# every effector x NLR pair (cartesian product of two FASTAs)
python make_protenix_batch.py all_pairs --fasta_a effectors.fasta --fasta_b nlrs.fasta -o batch_inputs

# explicit pairs from a TSV/CSV (columns: idA, idB; sequences pulled from the FASTAs)
python make_protenix_batch.py pairs     --pairs pairs.tsv --fasta_a effectors.fasta --fasta_b nlrs.fasta -o batch_inputs
```

**Modes**

| Mode | Builds | Needs |
| --- | --- | --- |
| `monomer`   | one job per sequence | `--fasta` |
| `homomer`   | each sequence as an `--copies` N-mer | `--fasta --copies` |
| `all_pairs` | cartesian product of two FASTAs (or all within-set pairs of one) | `--fasta_a [--fasta_b]` |
| `pairs`     | explicit `idA,idB` rows from a TSV/CSV | `--pairs --fasta_a [--fasta_b]` |

**Common options** (applied to every job)

- `--ligand CCD_ATP` — a CCD code, a SMILES string, or `FILE_/path.sdf`; `--ligand_copies N`
- `--ion MG` — a bare CCD ion code (e.g. `MG`, `ZN`, `NA`; accidental `CCD_` prefix is stripped); `--ion_copies N`
- `--copies_a` / `--copies_b` — copy number per partner in `all_pairs` / `pairs`
- `--include_self` — in single-FASTA `all_pairs`, also pair each sequence with itself
- `--seeds 101,102,103` — embed `modelSeeds` in each job (for `protenix pred --use_seeds_in_json true`)
- `--chunk 50` — split a large screen into runnable files (`batch_001.json`, `batch_002.json`, …)
- `-o` / `--out_dir`, `--name` — output directory and base filename

Each run also writes a `*_manifest.csv` (json file × job name × number of entities). Sequences are
validated (trailing `*` stop codons and `-` gaps are stripped), duplicate FASTA IDs raise an error
instead of silently overwriting, and job names are sanitized and strictly deduplicated.

---

## Outputs

Per run (under `OUT_DIR/run_<YYYYMMDD_HHMMSS>_<name>/`):

- `model_used.txt` — exact model checkpoint name used for the run
- `<job>/seed_<n>/predictions/` — Protenix `.cif` models + `*_summary_confidence_*.json`
- `<job>/seed_<n>/pae/` — `pae_<model>.npz` (per-token, ChimeraX ≥1.10 + ipSAE), heatmap `.png`, ipSAE `.txt`/`.pml` outputs, and optional ColabFold `.json`
- `batch_summary.csv`, `batch_confidence_all_models.csv`, `batch_confidence_best_per_job.csv` *(batch)*
- `batch_perjob_seed_means.csv` *(batch — pTM / ipTM / ipSAE max & min mean ± std + clash counts across seeds)*
- `ipsae_all_chain_pairs.csv`, `ipsae_best_per_job.csv`
- `interface_contacts_all_jobs.csv` (+ per-job `<job>/interface_contacts.csv`)

**Viewing PAE in ChimeraX** (≥1.10, ligand-safe):
```
open <model>.cif
open pae_<model>.npz structure #1
```
For older ChimeraX / protein-only complexes, tick `export_colabfold_json` in cell `9c` / `B5` and open
`<job>_<seed>_pae.json` with `format pae`.

---

## Notes & tips

- **Blackwell GPUs (`sm_120+`).** Stock wheels lack `sm_120` kernels and Protenix's fused LayerNorm is
  precompiled without it. Cell 2 detects `sm_120+`, sets `LAYERNORM_TYPE=torch`, and automatically
  installs nightly cu128 PyTorch in a subprocess (no restart needed; cell `2c` is kept as a manual
  fallback). Inference explicitly passes `--enable_fusion false` on Blackwell because Protenix's CLI
  defaults `--enable_fusion` to `True`. An **A100** needs none of this and is the reliable fallback.
- **MSA.** Uses the public ColabFold server (`api.colabfold.com`) via `msa_dedup` (each unique protein
  sequence searched once, cached by SHA-1 under `MSA_DIR/_seqcache`, with configurable timeout & retries).
  Switching `msa_server_mode` to `"protenix"` routes to `https://protenix-server.com/api/msa`.
- **PAE is per-token.** For protein–protein complexes token = residue; for complexes with ligands, each
  ligand heavy atom is its own token. Both PAE heatmap chain dividers and the Boltz-mode `.npz` export
  follow per-token indexing.
- **ipSAE** runs in Boltz mode (`.npz` + `.cif`) with staged `plddt_*.npz` and `confidence_*.json` so
  `pDockQ`, `pDockQ2`, and `ipTM_af` are computed accurately (default cutoffs 10/10). Note that
  `ipsae.py` safely masks out ligand/ion tokens when aligning polymer PAE, and evaluates
  **polymer–polymer** interfaces only (monomers and single-protein + ligand runs produce no pair rows).

## Built on

- **Protenix** — ByteDance · <https://github.com/bytedance/Protenix>
- **ColabFold MSA server** — Mirdita et al., *Nat. Methods* (2022)
- **ipSAE** — Dunbrack, *bioRxiv* (2025) · <https://github.com/DunbrackLab/IPSAE>
- **MolView** — Steven Yu · <https://github.com/54yyyu/molview>
- **ChimeraX** — Pettersen et al., *Protein Sci.* (2021)

## License

MIT — see [LICENSE](LICENSE). The bundled tools (Protenix, ipSAE, MolView, ColabFold) keep their own
licenses; please cite them if you use this in published work.
