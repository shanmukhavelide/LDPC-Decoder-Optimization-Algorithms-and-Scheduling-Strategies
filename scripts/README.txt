FIGURES 3 AND 4 package - LDPC replication (Choi et al., ICT Express 2026) - GPS L1C (1200,600) and cropped 5G NR BG1 (1128,528)

REQUIREMENTS: MATLAB R2019a+ (R2025a+ for the light-theme figure export), Parallel Computing Toolbox recommended (4+ cores),
              a C compiler for RBP (MATLAB add-on "MinGW-w64 C/C++ Compiler" on Windows, installed from inside MATLAB).

STEPS ON EACH PC
 1. Unzip, open MATLAB, set the Current Folder to this folder.
 2. mex -O ldpc_rbp_mex.c        (once. If it fails, run only SCHEDS = {'Flooding','LBP'} and leave RBP to a PC where it works.)
 3. smoke_test                   (about 3 minutes; every line must say OK)
 4. parpool                      (optional; the script starts it automatically)
 5. Open the run_fig3_fig4.m script, edit ONLY the CONFIG block (CODE, ALGOS, SCHEDS, TAG, BUDGET_H), and run it.
    Keep the laptop plugged in, never sleeping, lid open. The script prints one progress line per finished curve.
 6. When it finishes (or you stop it), send the .mat file(s) it produced (fig34_*.mat) to the project lead.

SUGGESTED SPLIT (each PC uses a different TAG so the output files do not overwrite each other)
   PC1: CODE='gps', ALGOS={'SP'}              PC2: CODE='gps', ALGOS={'NMS'}        PC3: CODE='gps', ALGOS={'OMS'}
   PC4: CODE='nr',  ALGOS={'SP'}              PC5: CODE='nr',  ALGOS={'NMS'}        PC6: CODE='nr',  ALGOS={'OMS'}
   RBP is about 10x slower per frame than LBP; give it its own PC (SCHEDS={'RBP'}) if you have one spare.

COMBINING RESULTS (project lead): put all returned .mat files into one folder with the code files and run
   plot_fig34
Files from different PCs are pooled (frame and error counts add up), so two PCs running the same curve with different TAGs
give a larger, more accurate sample.

HONEST NOTES
 * Every point stops at 100 frame errors or at its time share of BUDGET_H, so points near FER=1e-4 can carry few errors;
   the plots hide points with < 10 errors and the table gives a 1-sigma uncertainty.
 * Sum-Product was validated against the paper's Table 5 (average iterations): within 0.06 iterations for Flooding and LBP.
 * RBP: our FER agrees with the paper, but our average iteration counts are lower than its Tables 5-6 (the paper does not
   define exactly what one RBP iteration counts).
 * Nothing here was tuned to match the paper: the only paper numbers used are the sampling windows of the table script.
