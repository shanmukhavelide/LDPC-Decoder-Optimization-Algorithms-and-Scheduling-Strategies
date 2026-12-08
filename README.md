# Comparative Analysis of Decoding Algorithms and Scheduling Strategies for LDPC Codes

A MATLAB and C-MEX simulation framework for implementing, replicating, and benchmarking **nine LDPC decoder configurations** across **three check-node update rules** and **three message-passing schedules** on standards-derived irregular LDPC codes (**GPS L1C** and **cropped 5G NR Base Graph 1**), based on Choi et al. (*ICT Express*, 2026).

---

## Abstract

Low-Density Parity-Check (LDPC) codes achieve near-Shannon-limit error correction under iterative Belief Propagation (BP), making them foundational to modern wireless and navigation standards. However, decoder efficiency and convergence depend strongly on the interplay between the check-node (CN) update rule and the message-passing scheduling strategy.

This project presents an independent MATLAB-based implementation and systematic comparative analysis of nine LDPC decoder configurations formed by pairing:
- **Check-Node Update Algorithms:** Sum-Product (**SP**), Normalized Min-Sum (**NMS**), and Offset Min-Sum (**OMS**)
- **Scheduling Strategies:** **Flooding**, Layered Belief Propagation (**LBP**), and Residual Belief Propagation (**RBP**)

All nine combinations are evaluated on two irregular LDPC codes—the **GPS L1C (1200, 600)** code (rate `0.5000`, `4,818` edges) and a **cropped 5G NR BG1 (1128, 528)** code (`Z = 24`, rate `0.4681`, `5,184` edges, `48` punctured bits)—over a BPSK-AWGN channel with Log-Likelihood Ratio (LLR) soft inputs at maximum iteration limits of $I_{\max} \in \{10, 25\}$.

The replicated results closely match the reference benchmark (34 of 36 required $E_b/N_0$ crossings at $\text{FER} = 10^{-4}$ within `0.1 dB`). Across both codes, **LBP** converges in roughly **40% fewer iterations** than Flooding with better FER at no extra per-iteration cost, while **RBP** minimizes iteration counts at the expense of ~2,400–2,600× higher per-iteration computational overhead and error-floor degradation (especially severe with OMS). **OMS paired with LBP** achieves the best overall performance–complexity trade-off, staying within `0.03–0.12 dB` of SP + LBP while eliminating multiplications and nonlinear $\tanh$ operations.

---

## Repository Structure

```text
.
├── .gitignore
├── README.md
├── startup.m                         # Adds src/, scripts/, tests/, and data/ to MATLAB path
│
├── src/
│   ├── encoders/                     # Parity-check matrix loaders & systematic encoders
│   │   ├── gf2_inv.m                 # GF(2) matrix inversion (Gauss-Jordan)
│   │   ├── gf2_lower_solve.m         # GF(2) forward substitution
│   │   ├── load_code.m               # Loads GPS L1C or cropped 5G NR BG1 H-matrix
│   │   ├── nr_cropped_H.m            # Constructs cropped 5G NR BG1 H-matrix (Z = 24)
│   │   ├── nr_cropped_encode.m       # Systematic encoder for cropped 5G NR BG1
│   │   ├── ru_parity_setup.m         # Richardson-Urbanke parity generator setup (GPS L1C)
│   │   └── surrogate_H.m             # Surrogate irregular parity-check matrix generator
│   │
│   ├── decoders/                     # Tanner graph builder, CN rules, schedules & MEX kernel
│   │   ├── build_graph.m             # Edge-list Tanner graph representation
│   │   ├── cnupdate.m                # Vectorized SP / NMS / OMS check-node updates
│   │   ├── decode_batch.m            # Frame-parallel Flooding & LBP decoder
│   │   ├── get_par.m                 # Selected NMS scaling (alpha) & OMS offset (beta)
│   │   ├── ldpc_rbp_mex.c            # C MEX max-heap Residual BP implementation
│   │   ├── ldpc_rbp_mex_original.c   # Original baseline C MEX RBP implementation
│   │   ├── ldpc_rbp_mex.mexw64       # Precompiled Windows 64-bit MEX binary
│   │   └── rbp_decode_matlab.m       # Pure-MATLAB RBP fallback implementation
│   │
│   └── utils/                        # Simulation runner, pooling, crossing & table helpers
│       ├── crossing_info.m           # Log-FER interpolation & 1-sigma error estimate
│       ├── ebn0_at_fer.m             # Eb/N0 crossing helper
│       ├── is_done.m                 # Result struct field check
│       ├── merge_results.m           # Pools frame/error counts across .mat result files
│       ├── paper_cross.m             # Reference crossing lookup
│       ├── paper_tables.m            # Reference paper Tables 3-6 values
│       └── simulate_point.m          # Monte Carlo SNR point simulator
│
├── scripts/                          # Simulation runners, sweeps, plotting & complexity scripts
│   ├── complexity_tables.m           # Analytical operation counts (Tables 1-2)
│   ├── demo_encoding_chain.m         # End-to-end encode -> BPSK -> AWGN -> LLR -> BER check
│   ├── tables_1_2.m                  # Complexity table formatter
│   ├── sweep_scaling*.m              # NMS alpha / OMS beta sweeps & top-up passes
│   ├── run_fig3_fig4.m               # FER vs Eb/N0 curves (Figs. 3 & 4)
│   ├── run_table3_table4.m           # Required Eb/N0 at FER = 1e-4 (Tables 3 & 4)
│   ├── run_table5_table6.m           # Average iterations at 2 & 3 dB (Tables 5 & 6)
│   ├── run_all.m                     # Full suite orchestrator
│   └── plot_*.m                      # Figure plotting & CSV export scripts
│
├── tests/                            # Verification & sanity tests
│   ├── smoke_test.m                  # Quick verification of all 9 decoders on both codes
│   ├── test_encoders.m               # Systematic encoder & syndrome checks (H * c' = 0)
│   ├── test_gps_l1c.m                # GPS L1C matrix & encoding verification
│   ├── test_rbp_mex_vs_matlab.m      # Numerical equivalence check: C MEX vs MATLAB RBP
│   └── test_rbp_robustness.m         # RBP edge-case & stability checks
│
├── data/
│   ├── codes/                        # Parity-check data (gps_l1c_H.txt/.mat, bg1_V_set1.csv)
│   └── sim_results/                  # Saved Monte Carlo .mat outputs
│
├── results/
│   ├── figures/                      # Generated PNG/FIG plots (Figs. 1-4 & BER checks)
│   └── tables/                       # Exported CSV tables (table1..table6)
│
├── docs/
│   ├── Report.pdf                    # Final Major Project Report
│   ├── MajProj_edit.docx             # Editable report source
│   ├── Abstract.docx                 # Project seminar abstract
│   ├── presentations/                # Review & Final presentation decks (.pptx)
│   └── references/                   # Reference paper & 3GPP / IS-GPS-800 standards
│
└── archive/                          # Superseded packages, zip backups & snapshots (gitignored)
```

---

## Requirements & Quick Start

### Prerequisites
- **MATLAB** R2019a or newer (R2025a+ recommended for light-theme figure export)
- **Parallel Computing Toolbox** (recommended for multi-core Monte Carlo runs)
- **C Compiler** (e.g., MinGW-w64 C/C++ Compiler on Windows) if recompiling `ldpc_rbp_mex.c`

### Setup & Verification
1. Open MATLAB with the repository root as the **Current Folder** (runs `startup.m` automatically, or invoke `startup` manually).
2. *(Optional)* Compile the C MEX Residual BP kernel:
   ```matlab
   mex -O src/decoders/ldpc_rbp_mex.c -outdir src/decoders
   ```
3. Run the verification suite:
   ```matlab
   test_encoders   % Verify GPS L1C & cropped 5G NR BG1 encoding (H * c' == 0)
   smoke_test      % Verify all 9 decoder-schedule combinations on both codes
   ```
4. Reproduce figures and tables from saved simulation data:
   ```matlab
   plot_fig34('data/sim_results/fig34_*.mat')
   plot_table34('data/sim_results/tbl34_*.mat')
   plot_table56('data/sim_results/tbl56_*.mat')
   complexity_tables
   ```

---

## Key Results Summary

### Required $E_b/N_0$ (dB) at $\text{FER} = 10^{-4}$

| Code | $I_{\max}$ | SP + Flooding | SP + LBP | SP + RBP | NMS + Flooding | NMS + LBP | NMS + RBP | OMS + Flooding | OMS + LBP | OMS + RBP |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **GPS L1C (1200, 600)** | 10 | 3.29 | **2.41** | 2.53 | 3.32 | 2.55 | 2.46 | 3.31 | **2.44** | 4.58 |
| **GPS L1C (1200, 600)** | 25 | 2.25 | **2.06** | 2.64 | 2.48 | 2.37 | 2.38 | 2.31 | **2.16** | 4.70 |
| **5G NR BG1 (1128, 528)** | 10 | 3.32 | **2.71** | 3.42 | 3.49 | 3.27 | 3.33 | 3.47 | **2.80** | 5.72 |
| **5G NR BG1 (1128, 528)** | 25 | 2.65 | **2.44** | 3.54 | 3.04 | 2.89 | 3.30 | 2.65 | **2.57** | 5.71 |

*See [results/tables](results/tables) and [docs/Report.pdf](docs/Report.pdf) for full iteration counts, statistical uncertainty, and per-iteration operation complexity tables.*

---

## Project Team

Department of Electronics & Communication Engineering, Vasavi College of Engineering (Autonomous), Hyderabad (2026–27):
- **Ibaad Ghori** (`1602-23-735-143`)
- **Shaik Rafooz** (`1602-23-735-178`)
- **Velide Shanmukha Srinivas** (`1602-23-735-179`)
- **Guide:** Dr. Vibha D. Kulkarni
- **Supervisors:** Dr. K. Veera Swamy, Dr. K. Deepti

---

## Primary References

1. H. Choi, G. Kim, H.-Y. Song, Y.-h. Ko, and J. Ahn, *"Performance of LDPC codes with various decoding algorithms and schedules,"* *ICT Express*, 2026.
2. 3GPP TS 38.212, *"Multiplexing and channel coding"* (5G NR Base Graph 1).
3. *NAVSTAR GPS Space Segment / User Segment L1C Interfaces*, IS-GPS-800.
