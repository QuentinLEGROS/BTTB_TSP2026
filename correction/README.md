# Breaking Toeplitz to See Ridges — corrected simulations

Quentin Legros and Karim Abed-Meraim, IEEE Transactions on Signal Processing (2026), [original article](https://doi.org/10.1109/TSP.2026.3741135).

The original simulations for Figs. 2–4 and 6–8 added real noise to complex signals. The corrected experiments use circular complex Gaussian noise, filtered for Fig. 4. The corrected results do not support the original low-SNR performance claims.

## MATLAB

Open this correction folder as the current folder in a fresh session. Do not add the entire repository to the MATLAB path. Use a recent MATLAB release with Signal Processing Toolbox and Statistics and Machine Learning Toolbox. The local functions are included. Keep author and license notices in the source files. COPYING-GPL-2.txt accompanies the functions bearing GPL notices.

- Run `reproduce_correction` to display the two corrected RMSE curves from median_rmse.csv without recomputing them. Styling may differ from the paper.
- Run `reproduce_correction('test')` in a fresh copy for two trials per SNR at -50 and 0 dB for each benchmark. This writes 10 TEST_ PNG/FIG pairs to fig and compares 40 values with the archived four-decimal console output in test_reference.csv (Fig. 6 then Fig. 7, increasing SNR, same method order as median_rmse.csv). A mismatch calls for checking MATLAB version, numerical differences and paths. These short runs are only installation checks.
- Run `reproduce_correction('full')` in another fresh copy for the complete simulations. This invokes Illustrations (original Figs. 2, 3, 4 and 8), Figure06 and Figure07. It takes substantial time, writes PNG and FIG files into fig and reports the maximum absolute difference from the archived medians. Both test and full modes stop if fig already exists to protect earlier results.

## Results

The two main plots correspond to Fig6_C10000 and Fig7_C10000. Unsuffixed Fig6 and Fig7 use C509. The first two columns of median_rmse.csv give the original figure number and SNR in dB. The ten remaining columns contain median RMSE in frequency bins over 500 realizations per SNR, recorded to four decimal places. PB tracks the spectrogram. A_PB and B_PB track the corresponding detector scores.

R and C denote real and circular complex calibration noise. The number is the calibration length in time samples. R509 preserves the original calibration protocol. C10000 is used for the main corrected curves. Each calibration was fixed across trials and SNRs. Short records are prefixes of the longer ones before unit-energy normalization, which also changes sample power with record length. The runs do not establish an optimal calibration length.
