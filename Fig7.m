%% =========================================================================
%  Real-Data Demo — Observed Spectrogram and Toeplitz-in-Time Saliency Map
%
%  Loads a real audio waveform, computes its STFT, and then computes the
%  *blind* Toeplitz-in-time structural saliency map using:
%      toeplitz_score_wss_blind(Fx, Wt, Wf, Llag, sigma_lag, opts)
%  The routine uses only the complex STFT Fx (no noise-only calibration).
%  Figure (2×1 panels): observed spectrogram (left) and saliency map (right).
%
%  Paper context
%  -------------
%  This is the real-data illustration for:
%     "Breaking Toeplitz to See Ridges"
%  The saliency is designed for WSS (possibly colored) noise: we equalize
%  the spectrum row-wise and measure departures from Toeplitz-in-time
%  structure on local band×time patches of the complex STFT.
%
%
%  Inputs  : none
%  Outputs : A 2×1 figure with (left) observed spectrogram, (right) saliency
%
%  Author  : Quentin Legros - quentin.legros@univ-orleans.fr
%  =========================================================================

clear all
close all
clc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Generate Figure 10 of the pper "Instantaneous Frequency and Amplitude
%  Estimation in Multi-Component Signals Using Stochastic EM Algorithm"
%  
%
%  Authors : Q.Legros (legros.quentin2@hotmail.fr), D.Fourer, S.Meignen and
%  M.A.Colominas
%  Date    : 22-Avr-2023
%
%

folder = './';
%% required paths 
addpath(folder);
addpath(strcat([folder 'tools']));
addpath(strcat([folder 'synchrosqueezedSTFT']));
addpath(strcat([folder 'Modul_EM']));
addpath(strcat([folder 'RD']));
addpath(strcat([folder 'BTTB']));
addpath(strcat([folder 'mData']));

addpath('./RRP_alg/');
addpath('./test/');
addpath('./TF_Toolbox/');

% Tfr parameter
L = 40;             % analysis window length for STFT
M = 512;            % number of frequency bins
M2 = floor(M/2);    % positive half-band length for plotting

[s,Fs] = audioread('/mData/OBVI.wav'); 
% NOTE: The path above is absolute. If your data sits under the repo, use
%       './mData/OBVI.wav'. We do not modify the code line by instruction.

Fs_out = 5000;                      % target sampling rate for repro
s = resample(s,Fs_out,Fs);          % resample audio to Fs_out
N = length(s);                      % time length (samples)

[tfr,stfr]  = tfrsgab2(s, M, L);    % complex STFT (toolbox backend)
Spect = abs(tfr(1:M2,:)).^2;        % positive half-band spectrogram (power)

Spectplot = abs(tfr(1:M2,:));       % magnitude for plotting if needed

N = size(Spect,2);                  % number of time frames

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                          Toeplitz
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% BLIND WSS detector options (all consumed inside toeplitz_score_wss_blind)
%  - sigEQ_f:   Gaussian smoothing (in frequency bins) for blind PSD equalization
%  - qmin/qmax: robust clamping percentiles for PSD profile before EQ
%  - epsEQ:     numerical floor to avoid division by ~0 in EQ gain
%  - epsReg:    Tikhonov regularization in lag pre-whitening (time domain)
%  - sigE_f/t:  light smoothing on energy map used for column-wise gating
%  - kMAD:      robust per-column threshold (median + kMAD·MAD)
%  - sigS_f/t:  final mild smoothing applied to the saliency map
%  - apod_f:    cosine apodization at band edges to reduce artifacts
%  - trim_prct: trimming percentile for robust time-lag covariance estimate
opts = struct();
opts.sigEQ_f   = 30;        % frequency smoothing for EQ (bins)
opts.qmin      = 5;         % low percentile clamp for PSD
opts.qmax      = 90;        % high percentile clamp for PSD
opts.epsEQ     = 1e-10;     % floor for EQ division
opts.epsReg    = 1e-9;      % lag-whitening regularization
opts.sigE_f    = 2;         % energy map smoothing (freq)
opts.sigE_t    = 2;         % energy map smoothing (time)
opts.kMAD      = 4.5;       % robust gating strength
opts.sigS_f    = 1.5;       % final saliency smoothing (freq)
opts.sigS_t    = 1.5;       % final saliency smoothing (time)
opts.apod_f    = 20;        % cosine apodization width (bins)
opts.trim_prct = 95;        % trimming for lag-cov estimation

alpha    = 0.5;             % (unused here for real data) AR(1) demo param
Wt       = 16;              % time half-width for local patch (L0=2*Wt+1)
Wf       = 12;              % freq half-width for local band (bins)
Llag     = 3;               % small-lag radius |τ|≤Llag for Toeplitz test
sigma_lag= 1.5;             % Gaussian weights on small lags

Fx          = tfrgab2(s,     M, L);         % (F x T) complex STFT (same backend)

[Score, aux] = toeplitz_score_wss_blind(Fx, Wt, Wf, Llag, sigma_lag, opts);
% [Score, ~] = toeplitz_score_white(Spect, L, Wt);

% Score:  Toeplitz-in-time saliency (higher = stronger local departure)
% aux:    struct with intermediate quantities (e.g., blind PSD, EQ gain)
% NOTE: The function uses only Fx (blind mode) and applies:
%       (i)  blind row-wise equalization via robust PSD(f),
%       (ii) local band×time Gramians,
%       (iii) small-lag off-diagonal energy normalized by the diagonal.

figure('Color','w');

% For readability, we display only the positive half-band [0..0.5]
Fpos = 1:floor(M/2);

% --- (left) Observed spectrogram (only used for visualization) ---
subplot(1,2,1);
imagesc( (abs(Fx(Fpos,:))).^1.1 );   % ^1.1: slight visual contrast boost
axis xy;                              % same as set(gca,'YDir','normal')
xlabel('Time (frames)');
ylabel('Frequency (normalized)');
yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});
title('Observed spectrogram');
colormap(parula);
colorbar;
axis tight; axis square;

% --- (right) Toeplitz-in-time saliency (blind) ---
subplot(1,2,2);
imagesc( Score(Fpos,:) );
axis xy;
xlabel('Time (frames)');
ylabel('Frequency (normalized)');
yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});
title('Toeplitz-in-time score (blind)');
colormap(parula);
colorbar;
axis tight; axis square;
