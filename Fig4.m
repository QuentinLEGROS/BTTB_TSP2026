%  Generates the clean (noise-free) spectrograms for two synthetic mixtures
%  used throughout the experiments in:
%
%     "Breaking Toeplitz to See Ridges"
%
%  Mixture A  : two components (constant IF + FM chirp)
%  Mixture B  : three components (constant IF + linear chirp + FM chirp)
%
%  We show |STFT|^2 on the positive frequency half-band (0..Nyquist).
%  These figures serve as visual references (ground truth appearance).
%
%  Author    : Quentin Legros
%  Contact   : quentin.legros@univ-orleans.fr
%
%  Inputs  : none
%  Outputs : Two figures (one per mixture), each showing a clean spectrogram
%            on the normalized frequency axis [0, 0.5].
%  ========================================================================

clearvars; close all; clc;

%% ------------------------------------------------------------------------
%  Paths (relative to this script)
%  ------------------------------------------------------------------------
folder = './';
addpath(folder);
addpath([folder 'tools']);                   % fmconst.m, fmlin.m, fmsin.m, …
addpath([folder 'synchrosqueezedSTFT']);     % tfrgab2.m (STFT backend)

%% ------------------------------------------------------------------------
%  STFT parameters
%  ------------------------------------------------------------------------
M = 500;    % number of frequency bins
L = 20;     % analysis window length (samples)
N = 500;    % signal length (time samples)

% Helper for plotting the positive half-band with normalized ticks
halfM   = floor(M/2);
ytick_y = [1, round(halfM/2), halfM];  % ~[0, 0.25, 0.5] in normalized freq
ytick_l = {'0','0.25','0.5'};

%% ========================================================================
%  Mixture A: constant IF + FM chirp
%  ========================================================================
%  Components:
%    - fmconst(N, f0)             : constant instantaneous frequency f0
%    - fmsin(N, fmin, fmax, ...)  : smooth FM component between [fmin, fmax]
%                                   (see fmsin.m for detailed arguments)
%  NOTE: The test generators return real-valued time series in [0,1] freq.
%        The STFT expects time series as column vectors.
%  ------------------------------------------------------------------------

X = zeros(N,2);
X(:,1) = fmconst(N, 0.10);                 % constant IF at 0.10 (normalized)
X(:,2) = fmsin(N, 0.30, 0.45, 320, 1, 0.3, +1); % FM chirp (example params)

x_clean_A = sum(X,2);                       % clean mixture (A)

% Complex STFT (size F×T); keep full band for now
TFR_A = tfrgab2(x_clean_A, M, L);

% Clean spectrogram (power): keep only positive half-band
Spect_A = abs(TFR_A(1:halfM, :)).^2;

% Plot
figure(1); clf;
imagesc(Spect_A);
set(gca,'YDir','normal');
xlabel('Time (frames)', 'FontSize',12);
ylabel('Frequency (norm.)', 'FontSize',12);
yticks(ytick_y);
yticklabels(ytick_l);
title('Clean spectrogram — Mixture A (const IF + FM)', 'FontSize',12);
axis square;

%% ========================================================================
%  Mixture B: constant IF + linear chirp + FM chirp
%  ========================================================================
%  Components:
%    - fmconst(N, f0)     : constant IF at 0.10
%    - fmlin(N, f1, f2)   : linear chirp from f1 to f2
%    - fmsin(…)           : FM chirp as above
%  ------------------------------------------------------------------------

X = zeros(N,3);
X(:,1) = fmconst(N, 0.10);                 % constant IF
X(:,2) = fmlin(N, 0.13, 0.30);             % linear chirp 0.13 -> 0.30
X(:,3) = fmsin(N, 0.30, 0.45, 320, 1, 0.3, +1);  % FM chirp

x_clean_B = sum(X,2);                       % clean mixture (B)

% STFT and spectrogram (power) on positive half-band
TFR_B   = tfrgab2(x_clean_B, M, L);
Spect_B = abs(TFR_B(1:halfM, :)).^2;

% Plot
figure(2); clf;
imagesc(Spect_B);
set(gca,'YDir','normal');
xlabel('Time (frames)', 'FontSize',12);
ylabel('Frequency (norm.)', 'FontSize',12);
yticks(ytick_y);
yticklabels(ytick_l);
title('Clean spectrogram — Mixture B (const IF + lin + FM)', 'FontSize',12);
axis square;

% End of file
