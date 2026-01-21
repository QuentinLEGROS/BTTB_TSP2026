clear all 
close all
clc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  FIGURE 6 (multi-component comparison) — Reproducible Script

%  Monte Carlo comparison of IF-estimation error (RMSE vs SNR) for several
%  published baselines and our proposed Toeplitz–BTTB detector used as a
%  saliency front-end. This script corresponds to the *multi-component*
%  benchmark (three ridges) used to generate Figure 6 in:
%
%     "Breaking Toeplitz to See Ridges"
%
%  Methods compared (switch/case below):
%    (1) Carmona/Brevdo (STFT + TV/variational masking)     [published]
%    (2) PseudoBay (β-divergence tracker, β=0.7)            [published]
%    (3) FRI-TLS                                            [published]
%    (4) Toeplitz–BTTB (ours, white-noise detector)         [this paper]
%    (5) FSST ridge (Su et al., TSP 2024)                   [published]
%    (6) STFT phase-ridge (Laurent & Meignen 2020/2021)     [published]
%
%  Reproducibility notes
%  ---------------------
%  • Do not change any code line below; only comments were added.
%  • The STFT backend is shared across methods (tfrgab2).
%  • Dependencies must be on the MATLAB path (see addpath section).
%  • The RMSE metric and normalization are the legacy ones from the codebase.
%  • In this script, for-loop ranges are currently restricted (e.g., single
%    SNR point, single MC trial, single method) as in the original file.
%    Restore full sweeps by uncommenting the indicated ranges if desired.
%
%  Inputs  : none
%  Outputs : RMSE curves vs SNR per method + a clean spectrogram preview
%
%  Authors : Quentin Legros (quentin.legros@univ-orleans.fr)
%            Karim Abed-Meraim
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

folder = './';
%% Required paths (adjust these if you move folders)
addpath(folder);
addpath(strcat([folder 'tools']));
addpath(strcat([folder 'synchrosqueezedSTFT']));
addpath(strcat([folder 'Brevdo']));        % Carmona/Brevdo mode extractor (STFT-TV)
addpath(strcat([folder 'FRI_lib']));
addpath(strcat([folder 'FSST']));          % FSST code (or rely on MATLAB fsst)
addpath(strcat([folder 'RD']));          % FSST code (or rely on MATLAB fsst)
addpath(strcat([folder 'PseudoBay']));
addpath(strcat([folder 'BTTB']));       % where detectIF_toeplitz_white.m lives

snr_range = [-70 20];     % SNR range (dB) used to build the SNR grid SNRt below
MCrep     = 200;          % # Monte Carlo runs per SNR (legacy default)

%% Time-frequency representation parameters (shared backend)
M = 500;                  % # frequency bins for STFT
L = 10;                   % analysis window length (samples)

%% Define clean test signal x0 (3 components)
N     = 500;              % signal length
% X     = zeros(N,Ncomp);

% First component — FM-like (low band)
% (The fmconst commented line is kept as a historical alternative.)
% X(:,1) = (fmconst(N, 0.1));
% tf0(:,1)= (0.1.*ones(N,1) .* M)+1; % IF Ground truth
[X(:,1),tf0(:,1)] = (fmsin(N,0.05,0.15,120,1,0.05,+1));
tf0(:,1) = (tf0(:,1) .* M) + 1; % IF ground truth in *bin* indices

% Second component — linear chirp (mid band)
X(:,2) = (fmlin(N,0.20,0.30));
tf0(:,2) = ((linspace(0.20,0.30,N)).*M) +1; % IF ground truth in bins

% Third component — FM chirp (upper band)
[X(:,3),tf0(:,3)] = (fmsin(N,0.3,0.49,320,1,0.3,+1));
tf0(:,3) = (tf0(:,3) .* M) + 1; % IF ground truth in bins

Ncomp = size(X,2);                % number of components (here 3)

x0 = sum(X,2);                    % clean mixture (time-domain)
X  = transpose(X);                % legacy orientation for some helpers

% STFT of the clean mixture (for visualization only; not used by methods)
[tfr_clean] = tfrgab2(x0, M, L);
Spect_clean = abs(tfr_clean(1:M/2,:)).^2;

figure
imagesc(Spect_clean)
% preview of the clean spectrogram (positive half-band); axes formatting
% is intentionally minimal here.

n_pad = 15;  % ignore boundary frames when scoring (stability vs edges)

%% Method parameters (legacy ones for PseudoBay/FRI)
Pnei   = 20; % output mask half-width for PseudoBay ridge extraction
ifplot = 0;  % plot intermediate PseudoBay results
ds     = 2;  % random-walk variance (PseudoBay tracker)

M0    = 10;                       % FRI frequency truncation
F_mat = compute_F(M,L);           % (toolbox) data distribution
F     = F_mat(:,200);             % truncate to data size (legacy param)

alpha = 0.5;                      % PseudoBay default param
beta  = 0.5;

%% --- Additional hyperparameters for our Toeplitz-BTTB method (white-noise regime) ---
Wt_toep          = 5;     % half temporal window (frames)
smoothSigma_toep = 1.0;   % (internal optional smoothing)
maxJumpFactor    = 3.0;   % (internal, for local negative-lobe search)
% (Kept for completeness; the detector call inside switch/case uses its
% own local Wt in this script.)

% tf0 = sort(tf0,2);     % (optional) per-frame sorting for order-invariant scoring

%% Methods to compare (labels must match switch/case below)
methods_name = { ...
  'Carmona/Brevdo', ... % (1)
  'PB-\beta=0.7', ...   % (2)
  'FRI TLS', ...        % (3)
  'RD', ...             % (4)
  'Toeplitz-BTTB (Proposed)', ...    % (5)
  'FSST ridge'          % (6)
};

% Indices of switch-case labels to run (edit to enable/disable methods)
methods_to_use = [1 2 3 4 5 6];

nb_methods = length(methods_to_use);
SNRt       = snr_range(1):5:snr_range(2);   % SNR grid used for the plot

%% Compute RMSE over ridge positions (normalized as in legacy code)
RMSE_out = zeros(length(SNRt), nb_methods);
idx = (n_pad+1):(M-n_pad);        % plages sans bords (legacy; not used here)

% NOTE: The following loops are *intentionally* restricted to a single SNR,
% a single method, and a single Monte Carlo trial (as in the provided code):
for indsnr = 1%:length(SNRt)
  fprintf(1, "+ SNR=%d dB \n", SNRt(indsnr));
  SNRi = 20%SNRt(indsnr);   % fixed SNR for this run (as in original code)

  for ind_met = 5%1:length(methods_to_use)
    RMSE = zeros(MCrep,1);

    for it = 1%:MCrep
      clc;
      disp(strcat(['Method : ', methods_name{ind_met}]));                        % progress info
      disp(strcat(['SNR : ',num2str(indsnr),' / ',num2str(length(SNRt))]));      % progress info
      disp(strcat(['Iter : ', num2str(it),' / ',num2str(MCrep)]));               % progress info

      % Add white Gaussian noise at target SNR (time-domain mixing)
      x = sigmerge(x0, randn(size(x0)), SNRi);

      % STFT of the noisy mixture (shared backend)
      [tfr]  = tfrgab2(x, M, L);
      Spect = abs(tfr(1:M/2,:)).^2;   % positive half-band spectrogram for methods expecting it

      switch(methods_to_use(ind_met))

        case 1  %%Brevdo STFT (Carmona/Brevdo STFT-TV)
            [~,mask,tf] = Brevdo_modeExtract(tfr, L, Ncomp, Pnei);
            tf = tf';   % ensure (T x Ncomp) for downstream scoring
%             x_hat = zeros(Ncomp,N);
%             for c = 1:Ncomp
%                x_hat(c,:) = real(rectfrgab(tfr .* mask(:,:,c), L, M));       
%             end
%             % Match components and reordering for comparison
%             [I,~] = match_components(X, x_hat); 
%             x_hat = x_hat(I,:);
%             tf = tf(:,I);

        case 2  %% Beta divergence (PseudoBay)
            beta  = 0.1; % beta divergence hyperparameter  ||  POSITIVE AND DIFFERENT TO 0
            div   = 2;   % 3 = Renyi
            [~,tf] = pseudoBay(tfr,Ncomp, M, L, div, beta, alpha, ds, Pnei, ifplot);
%             x_hat = zeros(Ncomp,N);
%             for c = 1:Ncomp
%                 x_hat(c,:) = real(rectfrgab(tfr(:,:) .* mask(:,:,c), L, M)); 
%             end
%             % Match components and reordering for comparison
%             [I,~] = match_components(X, x_hat); 
%             x_hat = x_hat(I,:);
%             tf = tf(:,I);

          case 3  %% FRI TLS
            Method = 2;
            M0 = 5;
            [tf,~] = estim_FRI(Spect,Ncomp,F,M0,Method);
%             I = sort_IF(tfr,tf,Pnei,X,M,L,Ncomp,N,0);
            % sorting modes for evaluation
%             tf = tf(:,I);

        case 4 % RD (Laurent & Meignen)
            Nr = Ncomp;
            sigma_s = 0.09;
            clwin = 10;
            [ m_SR_Cl,m_SR_MB,m_LCR_Cl, m_LCR_MB, STFT, Cs_simple] = Nils_modeExtract(x, M, Nr, sigma_s, clwin );
            tf = Cs_simple';
%             I = sort_IF(tfr,tf,Pnei,X,M,L,Ncomp,N,0);
%             tf = tf(:,I);

          case 5 % Proposed Toeplitz-BTTB (white-noise detector)
            Wt = 5;                      % local time half-width for Detector A
            Spect = abs(tfr).^2;         % FULL-BAND spectrogram for the score
            [Score, aux] = toeplitz_score_white(Spect, L);
            Score = Score(1:M/2,:);      % keep positive half-band for the tracker
            alpha = 0.7;
            beta  = 0.5;                 % beta divergence hyperparameter  ||  POSITIVE AND DIFFERENT TO 0
            div   = 3;                   % 3 = Renyi (as in original code for this figure)
            [~,tf] = pseudoBayToepl(Score,Ncomp, M, L, div, beta, alpha, ds, Pnei, ifplot);
%             x_hat = zeros(Ncomp,N);
%             for c = 1:Ncomp
%                 x_hat(c,:) = real(rectfrgab(tfr(:,:) .* mask(:,:,c), L, M)); 
%             end
%             % Match components and reordering for comparison
%             [I,~] = match_components(X, x_hat); 
%             x_hat = x_hat(I,:);
%             tf = tf(:,I);

        case 6 % FSST ridge (dynamic programming)
            lambda   = 1.0;
            maxJump  = max(2, round(0.02*(M/2)));
            smooth_f = 1.0;

            tf = fsst_ridge_dp(x, M, L, Ncomp, lambda, maxJump, smooth_f);

%             % Fit IFs (unchanged)
%             [mask] = compMask(tf,Pnei,N,0);
%             x_hat = zeros(Ncomp,N);
%             for c = 1:Ncomp
%                 x_hat(c,:) = real(rectfrgab(tfr .* mask(1:M,:,c), L, M));
%             end
%             [I,~] = match_components(X, x_hat);
%             x_hat = x_hat(I,:);
%             tf = tf(:,I);
      end % switch

      tf = sort(tf,2);  % per-frame sort for order-invariant scoring (Ncomp≥2)
      % RMSE on ridge positions, normalized as in legacy code (no sqrt)
      RMSE(it) = sum(sum((tf(n_pad:(end-n_pad),:) - tf0(n_pad:(end-n_pad),:)).^2)./(M*M));
%       E   = tf(idx,:) - tf0(idx,:);         
%       RMSE(it) = sqrt(mean(E(:).^2));
    end % MC

%     RMSE_out(indsnr, ind_met) = mean(RMSE);
    RMSE_out(indsnr, ind_met) = mean(RMSE);

%     % (Debug/inspection) plot estimated vs true IF curves if needed:
%     % figure(ind_met); hold on; plot(tf); plot(tf0); hold off;
      
  end % methods
end % SNR sweep

% Plot (unchanged style — colors/markers defined below)
cols = {'k-x' 'b-x' 'g-x' 'r-x' 'k-o' 'b-o' 'g-o' 'r-o' 'k--' 'b--' 'g--' 'r--' 'k-v' 'b-v' 'g-v'};
leg  = {};

figure(1)
for ind_met = 1:nb_methods
  if ind_met == 1, hold off; else, hold on; end
  h(ind_met) = plot(SNRt, squeeze(RMSE_out(:,ind_met)), cols{ind_met});
  xlabel('SNR (dB)', 'FontSize', 14)
  ylabel('RMSE', 'FontSize', 14)
  leg{ind_met} = methods_name{ind_met};
end
legend(h, leg, 'location', 'NorthWest', 'FontSize', 8)
grid on
