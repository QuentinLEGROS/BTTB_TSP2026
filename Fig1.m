%  Generates the demo figure (clean spectrogram, noisy spectrogram at a
%  target SNR, and the Toeplitz-deviation saliency map) used in the paper:
%
%    "Breaking Toeplitz to See Ridges"
%
%  It implements the white-noise (or pre-whitened) regime where the null
%  spectrogram covariance is block–Toeplitz with Toeplitz blocks (BTTB).
%  The detector projects local frequency–frequency covariances onto the
%  Toeplitz subspace and uses the residual as a saliency score.
%
%  Authors   : Quentin Legros
%  Contact   : quentin.legros@univ-orleans.fr
%
%  Inputs  : none
%  Outputs : A figure with three panels:
%            (1) Clean spectrogram
%            (2) Noisy spectrogram at the chosen SNR
%            (3) Toeplitz-deviation saliency (Detector A)
%  

clear all
close all
clc
% rng(0,'twister');                      % deterministic randomness

%% ------------------------------------------------------------------------
%  Paths (relative to this script)
%  ------------------------------------------------------------------------
%  folder                 : project root (adjust if needed)
%  ./tools/               : test-signal generators (e.g., fmsin.m), misc utils
%  ./synchrosqueezedSTFT/ : STFT backend (tfrgab2.m)
%  ./ToepBib/             : Toeplitz detector (toeplitz_score_white.m)
%  ------------------------------------------------------------------------
folder = './';
addpath(folder);
addpath([folder 'tools']);
addpath([folder 'synchrosqueezedSTFT']);
addpath([folder 'BTTB']);   % contains toeplitz_score_white.m

%% ------------------------------------------------------------------------
%  Time–frequency representation parameters
%  ------------------------------------------------------------------------
%  M  : number of frequency bins (frequency grid size)
%  L  : analysis window length (in samples/frames)
%  N  : signal length (in samples)
%  Wt : half time-width (in frames) for the local covariance in Detector A
%  ------------------------------------------------------------------------
M  = 1000;    % frequency bins (F = M)
L  = 10;      % analysis window size (STFT)
N  = 500;     % signal length
Wt = 5;       % half time-width for local covariance (patch is length 2*Wt+1)

%% ------------------------------------------------------------------------
%  Define a clean test signal (single FM component)
%  ------------------------------------------------------------------------
%  fmsin signature (see tools/fmsin.m):
%    fmsin(N, fmin, fmax, fs, amplitude, ... )
%  Here it generates a smooth FM chirp between normalized freqs 0.15→0.35.
%  NOTE: We follow the original scripts’ normalization practice; dividing
%  by sum(x0) keeps a controlled scale for SNR mixing. Depending on your
%  conventions, you might prefer an energy normalization (norm(x0) or rms).
%  ------------------------------------------------------------------------
X(:,1) = fmsin(N, 0.15, 0.35, 320, 1, 0.3, +1); % FM chirp (see fmsin.m)
x0 = sum(X,2);
x0 = x0 ./ sum(x0);                   % amplitude normalization (as in scripts)

%% ------------------------------------------------------------------------
%  Clean spectrogram (full band, used by the score function)
%  ------------------------------------------------------------------------
%  tfrgab2 : STFT backend (Gabor transform) returning a complex STFT.
%  We use the magnitude-squared as the spectrogram.
%  Output shapes:
%    tfr_clean      : M x T complex STFT (we take rows 1:M explicitly)
%    Spect_clean    : F x T real, nonnegative (F==M here)
%  ------------------------------------------------------------------------
tfr_clean  = tfrgab2(x0, M, L);
Spect_clean = abs(tfr_clean(1:M,:)).^2;     % (F x T)
[F, T] = size(Spect_clean);                 % sanity: F should be M

%% ------------------------------------------------------------------------
%  Additive white Gaussian noise at target SNR (in dB)
%  ------------------------------------------------------------------------
%  sigmerge(x, n, SNRdB) returns x + alpha*n s.t. the resulting SNR is SNRdB.
%  We use randn white noise and then compute its spectrogram.
%  ------------------------------------------------------------------------
SNRdB = -50;                                % very low SNR (hard case)
x = sigmerge(x0, randn(size(x0)), SNRdB);   % noisy observation
tfr_noisy   = tfrgab2(x, M, L);
Spect_noisy = abs(tfr_noisy(1:M,:)).^2;     % (F x T)

%% ------------------------------------------------------------------------
%  Toeplitz-deviation score (Detector A: white-noise regime)
%  ------------------------------------------------------------------------
%  toeplitz_score_white(S, L, Wt) computes the local Toeplitz residual:
%    Inputs :
%      S  : F x T nonnegative spectrogram (full band)
%      L  : analysis window length (used for consistency with STFT params)
%      Wt : half time-width for local time patches (2*Wt+1 frames)
%    Outputs:
%      Score : F x T saliency map (higher = larger local departure from
%              frequency-Toeplitz covariance within the time patch)
%      info  : struct with optional diagnostics (unused here)
%  ------------------------------------------------------------------------
[Score, ~] = toeplitz_score_white(Spect_noisy, L, Wt);

%% ------------------------------------------------------------------------
%  Plot: clean spectrogram / noisy spectrogram / Toeplitz score
%  ------------------------------------------------------------------------
%  We display the positive half-band (1:F/2) since the test signal occupies
%  low-to-mid normalized frequencies in this demo.
%  Axes are “time (frames)” and “normalized frequency”.
%  ------------------------------------------------------------------------
figure(1); clf;

subplot(1,3,1);
imagesc(Spect_clean(1:floor(F/2),:));
set(gca,'YDir','normal');
xlabel('Time (frames)','FontSize',12);
ylabel('Frequency (norm.)','FontSize',12);
yticks([1, round(F/4), round(F/2)]);
yticklabels({'0','0.25','0.5'});
title('Signal spectrogram','FontSize',12);
axis square; % consistent aspect across subplots
% colorbar;  % uncomment if you want color scales

subplot(1,3,2);
imagesc(Spect_noisy(1:floor(F/2),:));
set(gca,'YDir','normal');
xlabel('Time (frames)','FontSize',12);
ylabel('Frequency (norm.)','FontSize',12);
yticks([1, round(F/4), round(F/2)]);
yticklabels({'0','0.25','0.5'});
title(sprintf('Noisy spectrogram (SNR = %d dB)', SNRdB),'FontSize',12);
axis square;
% colorbar;

subplot(1,3,3);
imagesc(Score(1:floor(F/2),:));
set(gca,'YDir','normal');
xlabel('Time (frames)','FontSize',12);
ylabel('Frequency (norm.)','FontSize',12);
yticks([1, round(F/4), round(F/2)]);
yticklabels({'0','0.25','0.5'});
title('Toeplitz-deviation score','FontSize',12);
axis square;
% colorbar;

% Optional: unify colormap for all panels (comment out if you prefer default)
% colormap(parula);

% End of file
