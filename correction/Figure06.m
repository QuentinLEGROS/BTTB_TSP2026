function RMSE_out = Figure06(test)
% Appel sans argument pour la campagne complete. Test_MC appelle cette fonction avec true.
if nargin==0, test=false; end
fig_folder = initialiser_bttb;
numero = 6;
rng(0,'twister');
if isempty(which('fsst')) || isempty(which('normpdf'))
    error('The RMSE comparison requires MATLAB fsst and normpdf.');
end

snr_range = [-70 20];     % SNR range (dB)
MCrep     = 500;          % # Monte Carlo runs

%% Time-frequency representation parameters (shared)
M = 500;                  % # frequency bins for STFT
L = 10;                   % analysis window length (samples)

%% Define clean test signal x0 (single FM component here)
N     = 500;              % signal length

% Third component - FM chirp (the hardest ridge in our mixtures)
[X(:,1),tf0(:,1)] = (fmsin(N,0.3,0.49,320,1,0.3,+1));
tf0(:,1) = (tf0(:,1) .* M) + 1; % IF Ground truth in bin indices (consistent with paper)

Ncomp = size(X,2);                % # components
x0 = sum(X,2);
X  = transpose(X);                

% STFT of the clean mixture (for reference/visualization, not used by methods)
[tfr_clean] = tfrgab2(x0, M, L);
Spect_clean = abs(tfr_clean(1:M/2,:)).^2;

n_pad = 30;  % ignore boundary frames when scoring (stability)


% Compute the Detector A calibration once before the Monte Carlo loops
Tframes = size(tfr_clean,2);
[W,noms] = calibrations_A(Tframes,M,L);
% Calibration fixe durant le balayage, bruit de test independant.
rng(202600+numero,'twister');

Pnei   = 20; % output mask half-width for PseudoBay ridge extraction
ifplot = 0;  % plot intermediate PseudoBay results
ds     = 2;  % random-walk variance (PseudoBay tracker)

M0    = 10;                       % FRI frequency truncation (legacy)
F_mat = compute_F(M,L);           % (toolbox) data distribution (legacy)
F     = F_mat(:,200);             % truncate to data size (legacy param)

alpha = 0.5;                      % PseudoBay default param (legacy)
beta  = 0.5;                      % (will be overwritten per case when needed)

Wt_toep          = 5;     % half temporal window (frames) for Detector A
smoothSigma_toep = 1.0;   % (kept for compatibility; actual smoothing may be inside code)
maxJumpFactor    = 3.0;   % (used by light extractor in other scripts; here we use PB)

%% Detector B parameters
Wt_B        = 5;      % half temporal width of the local patch
Wf_B        = 12;     % half frequency width of the local band
Llag_B      = 5;      % largest temporal lag included in the score
sigma_lag_B = 2.0;    % Gaussian weighting of the temporal lags

% tf0 = sort(tf0,2);   % (for multi-ridge) sort component IFs per frame for order-invariant error

%% Methods to compare
methods_name = {'Carmona/Brevdo','PB','FRI TLS','RD','A + PB C509', ...
                'FSST ridge','B + PB','A + PB R509','A + PB C10000','A + PB R10000'};
methods_to_use = 1:10;
cal_index = [0 0 0 0 1 0 0 2 3 4];
nb_methods = numel(methods_to_use);
SNRt = snr_range(1):5:snr_range(2);
prefix = '';
if test
    MCrep = 2;
    SNRt = [-50 0];
    prefix = 'TEST_';
end
fprintf('Figure %d, %d tirages par SNR. Colonnes des medianes :\n',numero,MCrep);
disp(methods_name);
RMSE_out = zeros(length(SNRt), nb_methods);
idx = (n_pad+1):(M-n_pad);        % (legacy) not used below; kept for reference

for indsnr = 1:length(SNRt)
  fprintf(1, "+ SNR=%d dB \n", SNRt(indsnr));
  SNRi = SNRt(indsnr);

  noise = (randn(N,MCrep) + 1i * randn(N,MCrep)) / sqrt(2);

  for ind_met = 1:length(methods_to_use)
    fprintf('  %s\n',methods_name{ind_met});
    RMSE = zeros(MCrep,1);

    for it = 1:MCrep
%       clc;
%       disp(strcat(['Method : ', methods_name{ind_met}]));                   % progress info
%       disp(strcat(['SNR : ',num2str(indsnr),' / ',num2str(length(SNRt))])); % progress info
%       disp(strcat(['Iter : ', num2str(it),' / ',num2str(MCrep)]));          % progress info

      % Add white Gaussian noise at target SNR (time-domain)
      x = sigmerge(x0, noise(:,it), SNRi);
      if ind_met == 1, verifier_snr(x,x0,SNRi); end

      % STFT of the noisy signal (shared backend)
      [tfr]  = tfrgab2(x, M, L);
      Spect = abs(tfr(1:M/2,:)).^2;   % half-band spectrogram for methods that expect it

      switch(methods_to_use(ind_met))

        case 1  %% (1) Brevdo STFT-TV extractor
            % Outputs a TF mask per mode and ridge curves 'tf'
            [~,mask,tf] = Brevdo_modeExtract(tfr, L, Ncomp, Pnei);
            tf = tf';    % ensure size (T x Ncomp) for scoring

        case 2  %% (2) Beta-divergence (PseudoBay)
            beta  = 0.7; % beta divergence hyperparameter ( >0 and != 0 )
            div   = 2;   % 2 = beta-div  (3 = Renyi, legacy option)
            [~,tf] = pseudoBay(tfr,Ncomp, M, L, div, beta, alpha, ds, Pnei, ifplot);
            % tf already (T x Ncomp) in our codebase

          case 3  %% (3) FRI TLS
            Method = 2;   % TLS
            M0 = 5;       % truncation
            [tf,~] = estim_FRI(Spect,Ncomp,F,M0,Method);
            
            % tf is (T x Ncomp)

        case 4 % (4) RD (Laurent & Meignen)
            Nr = Ncomp;
            sigma_s = 0.09;
            clwin = 10;
            [ m_SR_Cl,m_SR_MB,m_LCR_Cl, m_LCR_MB, STFT, Cs_simple] = Nils_modeExtract(x, M, Nr, sigma_s, clwin );
            tf = Cs_simple';   % ensure (T x Ncomp)

          case {5,8,9,10} % (5) Proposed Toeplitz-BTTB (Detector A + PB tracker)
            Wt = 5;                                % local time half-width (kept local)
            Spect_full = abs(tfr).^2;              % FULL BAND for the score function
            Score = toeplitz_score_white(Spect_full, Wt_toep, W{cal_index(ind_met)});
            Score = Score(1:M/2,:);                % keep positive half-band
            beta  = 0.7;                           % β-div hyperparameter (>0, !=0)
            div   = 2;                             % 2 = beta-div
            [~,tf] = pseudoBayToepl(Score,Ncomp, M, L, div, beta, alpha, ds, Pnei, ifplot);
            % tf is (T x Ncomp)

        case 6 % (6) FSST ridge (DP)
            lambda   = 1.0;
            maxJump  = max(2, round(0.02*(M/2)));
            smooth_f = 1.0;
            tf = fsst_ridge_dp(x, M, L, Ncomp, lambda, maxJump, smooth_f);
            % tf is (T x Ncomp)


        case 7 % (7) Detector B + same pseudo-Bayesian tracker
            Score = toeplitz_score_wss_blind( ...
                tfr, Wt_B, Wf_B, Llag_B, sigma_lag_B);
            Score = Score(1:M/2,:);      % keep positive half-band
            beta  = 0.7;                 % same tracker as Detector A
            div   = 2;                   % beta-divergence
            [~,tf] = pseudoBayToepl(Score,Ncomp, M, L, div, beta, ...
                alpha, ds, Pnei, ifplot);
      end % switch

      if ~isequal(size(tf), [N Ncomp]) || any(~isfinite(tf(:)))
          error('Invalid IF estimates for %s at %g dB, trial %d.', methods_name{ind_met}, SNRi, it);
      end
      tf = sort(tf,2);  % sort ridges per frame (order-invariant scoring if Ncomp>1)

      tf_q  = round(tf);
      tf0_q = round(sort(tf0,2));

      % Exclude n_pad frames at both ends for stability
      E = tf_q((1+n_pad):(end-n_pad),:) - tf0_q((1+n_pad):(end-n_pad),:);

      RMSE(it) = sqrt( mean( E(:).^2 ) );   % <-- New: true RMSE in bins




    end % MC

    % Aggregate across Monte Carlo runs with the *median* (paper)
    RMSE_out(indsnr, ind_met) = median(RMSE);




  end % methods
  disp(RMSE_out(indsnr,:));
end

% Une planche par calibration pour garder les sept methodes lisibles.
% Fig6.png et Fig7.png correspondent a la calibration complexe courte.
for k = 1:4
    indices = [1 2 3 4 find(cal_index==k) 6 7];
    fig = figure('Color','w','Position',[60 60 980 640]);
    hold on
    styles = {'k-x','b-x','g-x','r-x','k-o','b-o','g-o'};
    for j = 1:7
        plot(SNRt,RMSE_out(:,indices(j)),styles{j},'LineWidth',1.25);
    end
    xlabel('SNR (dB)');
    ylabel('Median RMSE (bins)');
    legend(methods_name(indices),'Location','best');
    grid on
    if test, title('TEST ONLY - 2 trials'); end
    suffix = ['_' noms{k}];
    if k==1, suffix=''; end
    fichier = sprintf('%sFig%d%s.png',prefix,numero,suffix);
    exporter_bttb(fig,fullfile(fig_folder,fichier));
    close(fig);
end
fig = figure('Color','w','Position',[60 60 980 640]);
plot(SNRt,RMSE_out(:,[5 8 9 10]),'-o','LineWidth',1.2);
legend(noms,'Location','best');
xlabel('SNR (dB)');
ylabel('Median RMSE (bins)');
grid on
if test, title('TEST ONLY - 2 trials'); end
exporter_bttb(fig,fullfile(fig_folder,sprintf('%sFig%d_calibrations.png',prefix,numero)));
close(fig);
end
