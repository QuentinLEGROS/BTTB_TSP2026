clear all
close all
clc

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Monte Carlo comparison of IF estimation RMSE vs SNR for several methods:
%    (1)  Carmona/Brevdo (STFT + TV/variational masking)  [published]
%    (2)  PseudoBay (beta-div, beta=0.7)                  [published]
%    (3)  FRI-TLS                                         [published]
%    (4)  Toeplitz-BTTB (ours, white-noise detector)      [this paper]
%    (5)  FSST ridge (Su et al., TSP 2024)                [published]
%    (6)  STFT phase-ridge (Laurent & Meignen 2020/2021)  [published]
%
%  Paper   : "Breaking Toeplitz to See Ridges"
%  Authors : Q. Legros (quentin.legros@univ-orleans.fr) and K. Abed-Meraim
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

folder = './';
%% Required paths (adjust if you move folders)
addpath(folder);
addpath(strcat([folder 'tools']));
addpath(strcat([folder 'synchrosqueezedSTFT']));
addpath(strcat([folder 'Brevdo']));        % Carmona/Brevdo mode extractor (STFT-TV)
addpath(strcat([folder 'FRI_lib']));
addpath(strcat([folder 'FSST']));          % FSST code (or rely on MATLAB fsst)
addpath(strcat([folder 'RD']));            % RD (Laurent & Meignen) toolbox
addpath(strcat([folder 'PseudoBay']));
addpath(strcat([folder 'BTTB']));      

snr_range = [-70 20];     % SNR range (dB)
MCrep     = 200;          % # Monte Carlo runs

%% Time-frequency representation parameters (shared)
M = 500;                  % # frequency bins for STFT
L = 10;                   % analysis window length (samples)

%% Define clean test signal x0 (single FM component here)
N     = 500;              % signal length

% Third component - FM chirp
[X(:,1),tf0(:,1)] = (fmsin(N,0.3,0.45,320,1,0.3,+1));
tf0(:,1) = (tf0(:,1) .* M) + 1; % IF Ground truth in bin indices

Ncomp = size(X,2);                % # components (here 1)
x0 = sum(X,2);
X  = transpose(X);                % legacy orientation for some helpers

% STFT of the clean mixture (for reference/visualization, not used by methods)
[tfr_clean] = tfrgab2(x0, M, L);
Spect_clean = abs(tfr_clean(1:M/2,:)).^2;

n_pad = 15;  % ignore boundary frames when scoring (stability)

%% Method parameters (legacy ones for PseudoBay/FRI)
Pnei   = 20; % output mask half-width for PseudoBay ridge extraction
ifplot = 0;  % plot intermediate PseudoBay results
ds     = 2;  % random-walk variance (PseudoBay tracker)

M0    = 10;                       % FRI frequency truncation
F_mat = compute_F(M,L);           % (toolbox) data distribution
F     = F_mat(:,200);             % truncate to data size

alpha = 0.5;                      % PseudoBay default param
beta  = 0.5;                      

%% --- Additional hyperparameters for our Toeplitz-BTTB method (white-noise regime) ---
Wt_toep          = 5;     % half temporal window (frames) for Detector A
smoothSigma_toep = 1.0;   % (kept for compatibility; actual smoothing may be inside code)
maxJumpFactor    = 3.0;   % (used by light extractor in other scripts; here we use PB)


%% Methods to compare (we keep 6 published/ours)
methods_name = { ...
  'Carmona/Brevdo', ... % (1)
  'PB-\beta=0.7', ...   % (2)
  'FRI TLS', ...        % (3)
  'RD', ...             % (4)
  'Toeplitz-BTTB (Proposed)', ...    % (5)
  'FSST ridge'          % (6)
};

% Indices of switch-case labels
methods_to_use = [1 2 3 4 5 6];

nb_methods = length(methods_to_use);
SNRt       = snr_range(1):5:snr_range(2);

%% Compute RMSE over ridge positions (normalized as in legacy code)
RMSE_out = zeros(length(SNRt), nb_methods);
idx = (n_pad+1):(M-n_pad);        % not used below; kept for reference

for indsnr = 1:length(SNRt)
  fprintf(1, "+ SNR=%d dB \n", SNRt(indsnr));
  SNRi = SNRt(indsnr);

  for ind_met = 1:length(methods_to_use)
    RMSE = zeros(MCrep,1);

    for it = 1:MCrep
      clc;
      disp(strcat(['Method : ', methods_name{ind_met}]));                 % progress info
      disp(strcat(['SNR : ',num2str(indsnr),' / ',num2str(length(SNRt))])); % progress info
      disp(strcat(['Iter : ', num2str(it),' / ',num2str(MCrep)]));        % progress info

      % Add white Gaussian noise at target SNR (time-domain)
      x = sigmerge(x0, randn(size(x0)), SNRi);

      % STFT of the noisy signal (shared backend)
      [tfr]  = tfrgab2(x, M, L);
      Spect = abs(tfr(1:M/2,:)).^2;   % half-band spectrogram for methods that expect it

      switch(methods_to_use(ind_met))

        case 1  %% (1) Brevdo STFT-TV extractor
            % Outputs a TF mask per mode and ridge curves 'tf'
            [~,mask,tf] = Brevdo_modeExtract(tfr, L, Ncomp, Pnei);
            tf = tf';    % ensure size (T x Ncomp) for scoring

        case 2  %% (2) Beta-divergence (PseudoBay)
            beta  = 0.1; % beta divergence hyperparameter ( >0 and != 0 )
            div   = 2;   % 2 = beta-div  (3 = Renyi, legacy option)
            [~,tf] = pseudoBay(tfr,Ncomp, M, L, div, beta, alpha, ds, Pnei, ifplot);
            % pseudoBay returns tf as columns; keep it as-is or transpose if needed
            % (in this codebase, tf is already (T x Ncomp) from pseudoBay)

          case 3  %% (3) FRI TLS
            Method = 2;   % TLS
            M0 = 5;       % truncation
            [tf,~] = estim_FRI(Spect,Ncomp,F,M0,Method);
            % tf is (T x Ncomp) here

        case 4 % (4) RD (Laurent & Meignen)
            Nr = Ncomp;
            sigma_s = 0.09;
            clwin = 10;
            [ m_SR_Cl,m_SR_MB,m_LCR_Cl, m_LCR_MB, STFT, Cs_simple] = Nils_modeExtract(x, M, Nr, sigma_s, clwin );
            tf = Cs_simple';   % ensure (T x Ncomp)

          case 5 % (5) Proposed Toeplitz-BTTB (Detector A + PB tracker)
            Wt = 5;                                % local time half-width (kept local)
            Spect_full = abs(tfr).^2;              % FULL BAND for the score function
            [Score, aux] = toeplitz_score_white(Spect_full, L);  % same call as your code
            Score = Score(1:M/2,:);                % keep positive half-band
            alpha = 0.7;
            beta  = 0.5;                           % β-div hyperparameter (>0, !=0)
            div   = 2;                             % 2 = beta-div
            [~,tf] = pseudoBayToepl(Score,Ncomp, M, L, div, beta, alpha, ds, Pnei, ifplot);
            % tf is (T x Ncomp)

        case 6 % (6) FSST ridge (DP)
            lambda   = 1.0;
            maxJump  = max(2, round(0.02*(M/2)));
            smooth_f = 1.0;
            tf = fsst_ridge_dp(x, M, L, Ncomp, lambda, maxJump, smooth_f);
            % tf is (T x Ncomp)
      end % switch

      tf = sort(tf,2);  % sort ridges per frame (order-invariant scoring if Ncomp>1)

      % =======================
      % RMSE (legacy formula):
      % =======================
      % original normalization used in the script:
      % sum over squared bin errors / (M*M), without sqrt
      RMSE(it) = sum(sum((tf(n_pad:(end-n_pad),:) - tf0(n_pad:(end-n_pad),:)).^2)./(M*M));

      % Note:
      %  - This keeps *exactly* the same metric as in your initial code.
      %  - Alternative (commented originally) was the true RMSE with sqrt(mean(.)).
    end % MC

    RMSE_out(indsnr, ind_met) = mean(RMSE);

  end % methods
end % SNR sweep

% ---------------------- Plot (unchanged) ----------------------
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
