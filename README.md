# Computational Interface Mapping & ESM-2 Mutational Scanning of Anti-CD38 Fab028 (PDB: 9VXL)

A reproducible Python pipeline for automated antibody–antigen interface extraction, zero-shot protein language model mutational scanning (**ESM-2**), and structural energetics benchmarking (**FoldX**) applied to affinity tuning of an anti-CD38 binder for Multiple Myeloma CAR-T engineering.

---

## Biological Context
Targeting **CD38** in Multiple Myeloma carries a significant risk of on-target/off-tumor toxicity and T-cell fratricide because CD38 is also expressed on healthy plasma cells and activated T cells. Tuning the binding affinity of the anti-CD38 Fab028 scFv—specifically at heavy-chain interface residue **Arg103 (R103)**—is a rational strategy to reduce low-density healthy-cell recognition while retaining activity against CD38-high myeloma cells.

Building on a prior structural analysis comparing the published **R103G** precedent against a proposed **R103Q** candidate, this pipeline automates interface mapping and expands the search space to **all 200 single-point substitutions** across the heavy-chain paratope.

---

## Pipeline Architecture
1. **Module 1 — Automated Interface Extraction (`BioPython`):**
   * Downloads `PDB: 9VXL` (mmCIF) and enforces **Author Chain IDs** (`Chain A`: CD38; `Chain B`: Fab028 Heavy; `Chain C`: Fab028 Light) to avoid RCSB label-chain mismatches.
   * Resolves crystallographic packing by evaluating symmetry mates and selecting the biologically relevant CDR–CD38 interface (`x+1, y, z+1` in space group $P\,2_12_12$).
   * Extracts all heavy-atom contacts within **4.0 Å** (25 residue pairs: 14 CD38 epitope residues, 10 heavy-chain paratope residues, 2 light-chain paratope residues) and confirms **Chain B Arg103** makes a tight contact with **CD38 Asp202 (2.766 Å)**, Asn120 (3.362 Å), and Cys119 (3.951 Å).
2. **Module 2 — Zero-Shot Mutational Scanning (`ESM-2`):**
   * Runs `facebook/esm2_t33_650M_UR50D` (masked marginal log-likelihood ratio scoring) on GPU across all 10 heavy-chain paratope positions (`T28, F29, S30, Y32, R53, F54, G101, E102, R103, D104`).
3. **Module 3 — Visualization & FoldX Benchmarking:**
   * Generates a 10×20 mutational landscape heatmap and benchmarks ESM-2 sequence likelihoods against 3D complex FoldX $\Delta\Delta G$ values.

---

## Key Findings

### 1. Paratope Mutational Tolerance (CDR-H1 vs. CDR-H3)
![Paratope Heatmap](fig1_paratope_esm2_heatmap.png)
* **CDR-H1 (`T28, F29, S30, Y32`)** is strongly conserved; nearly all substitutions receive heavily negative ESM-2 scores, indicating high structural/evolutionary constraint.
* **CDR-H3 (`G101–D104`, including `R103`)** shows substantially higher mutational tolerance, confirming it as a safer region for rational affinity tuning.

### 2. Method Divergence at R103: Sequence Likelihood vs. 3D Energetics
![ESM-2 vs FoldX](fig2_r103_esm2_vs_foldx.png)
* **ESM-2 (Single-Chain Sequence):** Strongly favors **R103G** (Rank #3/20, LLR `+0.79`) while penalizing **R103Q** (Rank #19/20, LLR `-0.85`).
* **FoldX (3D Complex Structure):** Previously predicted the opposite trend at the interface, with **R103Q** showing a smaller binding penalty (`+1.34 ± 0.17 kcal/mol`) than **R103G** (`+3.17 ± 0.28 kcal/mol`), though both showed destabilizing isolated-Fab scores (`+4.93` vs. `+5.54 kcal/mol`).
* **Takeaway:** Because ESM-2 evaluates the isolated heavy-chain sequence without antigen context (unaware of the `R103–Asp202` interaction), sequence-only models and structure-based energy functions capture complementary—and sometimes conflicting—constraints.

### 3. Next-Priority Candidates & Developability Filtering
Combining ESM-2 scores with structural/biochemical developability filters identifies stronger follow-up candidates at position 103:
* **Top Candidates (`R103S`, `R103N`, `R103T`):** **R103S** (Rank #1, `+0.90`) and **R103N** (Rank #8, `+0.01`, a one-carbon-shorter analog of R103Q) remove the positive charge to tune down `Asp202` binding while retaining polar H-bonding capacity and favorable evolutionary likelihood.
* **Filtered Out:** **R103C** (Rank #2, `+0.80`) is excluded due to unpaired-cysteine aggregation/disulfide scrambling risk; **R103D** (Rank #6, `+0.23`) risks electrostatic repulsion against `CD38 Asp202`.

---

## Limitations
* **Computational Only (`Modelled ≠ Tested`):** Neither ESM-2 log-likelihood ratios nor FoldX $\Delta\Delta G$ values are experimental $K_D$, thermal stability, or cellular cytotoxicity measurements.
* Experimental validation (SPR/BLI binding kinetics against CD38, thermal shift assays, and CAR-T functional killing assays) is required before advancing any variant.

---

## Repository Structure
* `CD38_Fab028_Pipeline.ipynb` — Complete Google Colab notebook (Modules 1–3)
* `9VXL_interface_contacts.csv` — Extracted 4.0 Å heavy-atom interface contact pairs
* `9VXL_heavy_paratope_esm2_scores.csv` — Full 10×20 ESM-2 zero-shot score matrix
* `fig1_paratope_esm2_heatmap.png` & `fig2_r103_esm2_vs_foldx.png` — High-resolution output figures
