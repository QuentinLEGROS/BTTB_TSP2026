function Figure04
% Correction for published Fig. 4 (original script: Fig3_v2.m).
%  Demo (blind): Clean/Noisy Spectrograms, Blind EQ Profile,
%                Detector B score at two SNRs (1x5 panel)

initialiser_bttb;
rng(0,'twister');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Paths
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
folder = [fileparts(mfilename('fullpath')) filesep];
addpath(folder);
addpath([folder 'tools']);
addpath([folder 'synchrosqueezedSTFT']);
addpath([folder 'BTTB']);   % toeplitz_score_wss_blind.m

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Parameters
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
L        = 10;
N        = 500;
M        = 1000;

SNR_dB   = -20;
SNR_dB_2 = -30;

Wt        = 20;
Wf        = 20;
Llag      = 5;
sigma_lag = 2.0;

opts = struct();
opts.sigEQ_f   = 6;
opts.qmin      = 5;
opts.qmax      = 95;
opts.epsEQ     = 1e-10;
opts.epsReg    = 1e-9;
opts.sigE_f    = 2;
opts.sigE_t    = 2;
opts.kMAD      = 2.5;
opts.sigS_f    = 1.2;
opts.sigS_t    = 1.2;
opts.apod_f    = 10;
opts.trim_prct = 95;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Synthesize signal
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
X        = zeros(N,1);
X(:,1)   = fmlin(N, 0.05, 0.45);

x_sig    = sum(X,2);
x_sig    = x_sig / max(abs(x_sig));

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Strongly colored noise with spectral peak near f = 0.25
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

f0 = 0.25;      % normalized frequency of spectral peak
r  = 0.98;      % pole radius: closer to 1 = sharper coloration

a = [1, -2*r*cos(2*pi*f0), r^2];

% Generate extra samples to remove filter transient
w = (randn(N + 2000,1) + 1i * randn(N + 2000,1)) / sqrt(2);
tmp = filter(1, a, w);

% Keep stationary part only
n_col = tmp(end-N+1:end);

n_col = n_col - mean(n_col);
n_col = n_col / (std(n_col) + 1e-12);

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Mix at two global SNRs using SAME noise realization
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Ex1 = mean(abs(x_sig).^2);
Ex2 = mean(abs(n_col).^2);

% -20 dB
hS = sqrt(Ex1 / (Ex2 * 10^(SNR_dB/10)));
x  = x_sig + hS*n_col;

% -30 dB
hS_2 = sqrt(Ex1 / (Ex2 * 10^(SNR_dB_2/10)));
x_2  = x_sig + hS_2*n_col;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  STFT
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

verifier_snr(x,x_sig,SNR_dB);
verifier_snr(x_2,x_sig,SNR_dB_2);
Fx          = tfrgab2(x,     M, L);
Fx_2        = tfrgab2(x_2,   M, L);
Fclean      = tfrgab2(x_sig, M, L);

Spect_noisy = abs(Fx).^2;
Spect_clean = abs(Fclean).^2;

[F,T] = size(Spect_noisy);

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Detector B
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Score = toeplitz_score_wss_blind( ...
    Fx, Wt, Wf, Llag, sigma_lag, ...
    opts.sigEQ_f, opts.qmin, opts.qmax, opts.epsEQ, opts.epsReg, ...
    opts.sigE_f, opts.sigE_t, opts.kMAD, opts.sigS_f, opts.sigS_t, ...
    opts.apod_f, opts.trim_prct);

Score_2 = toeplitz_score_wss_blind( ...
    Fx_2, Wt, Wf, Llag, sigma_lag, ...
    opts.sigEQ_f, opts.qmin, opts.qmax, opts.epsEQ, opts.epsReg, ...
    opts.sigE_f, opts.sigE_t, opts.kMAD, opts.sigS_f, opts.sigS_t, ...
    opts.apod_f, opts.trim_prct);

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Panel (5): Blind EQ profile
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% 1) Try aux
have_aux_gain = false;

if exist('aux','var') && isstruct(aux)
    if isfield(aux,'gEQ')
        gEQ = aux.gEQ(:);
        have_aux_gain = true;

    elseif isfield(aux,'g')
        gEQ = aux.g(:);
        have_aux_gain = true;

    elseif isfield(aux,'gain')
        gEQ = aux.gain(:);
        have_aux_gain = true;
    end
end

have_aux_psd = false;

if exist('aux','var') && isstruct(aux)

    % raw PSD estimate
    if isfield(aux,'Prow_blind')
        Prow_blind = aux.Prow_blind(:);
        have_aux_psd = true;

    elseif isfield(aux,'Praw')
        Prow_blind = aux.Praw(:);
        have_aux_psd = true;

    elseif isfield(aux,'PSD_raw')
        Prow_blind = aux.PSD_raw(:);
        have_aux_psd = true;
    end

    % smoothed/clamped PSD used for EQ
    if isfield(aux,'Prow_s')
        Prow_s = aux.Prow_s(:);
        have_aux_psd = true;

    elseif isfield(aux,'Psmooth')
        Prow_s = aux.Psmooth(:);
        have_aux_psd = true;

    elseif isfield(aux,'PSD_smooth')
        Prow_s = aux.PSD_smooth(:);
        have_aux_psd = true;
    end
end

%% If missing in aux
if ~exist('Prow_blind','var') || isempty(Prow_blind)
    Prow_blind = median(abs(Fx).^2, 2);
end

if ~exist('Prow_s','var') || isempty(Prow_s)

    sigEQ = max(0, opts.sigEQ_f);

    if sigEQ > 0
        k  = max(1, ceil(3*sigEQ));
        gk = exp(-((-k:k).^2)/(2*sigEQ^2));
        gk = gk / sum(gk);

        Prow_s = conv(Prow_blind, gk', 'same');
    else
        Prow_s = Prow_blind;
    end

    lo = prctile(Prow_s, opts.qmin);
    hi = prctile(Prow_s, opts.qmax);

    Prow_s = min(max(Prow_s, lo), hi);
    Prow_s = max(Prow_s, opts.epsEQ);
end

if ~have_aux_gain
    gEQ = 1 ./ sqrt(Prow_s + opts.epsEQ);
end

%% True after-EQ profile
Fx_eq = bsxfun(@times, Fx, gEQ);
PSD_after_true = median(abs(Fx_eq).^2, 2);

%% Predicted after-EQ profile
PSD_pred = (gEQ.^2) .* Prow_s;

%% Positive frequencies
Fpos   = 1:floor(F/2);
f_norm = (Fpos-1)/M;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Figure: 1 x 5
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

assert(all(isfinite(Score(:))) && all(isfinite(Score_2(:))));
figure('Color','w');

set(gcf, ...
    'Color','w', ...
    'Units','pixels', ...
    'Position',[50 180 2200 420]);

%% 1 — clean
subplot(1,5,1);

imagesc(Spect_clean(Fpos,:));
set(gca,'YDir','normal');

xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);

yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});

title('Clean spectrogram (reference)','FontSize',12);

axis square;

%% 2 — noisy at -20 dB
subplot(1,5,2);

imagesc(Spect_noisy(Fpos,:));
set(gca,'YDir','normal');

xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);

yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});

title(sprintf('Noisy spectrogram (SNR = %d dB)', SNR_dB), ...
    'FontSize',12);

axis square;

%% 3 — Detector B at -20 dB
subplot(1,5,3);

imagesc(Score(Fpos,:));
set(gca,'YDir','normal');

xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);

yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});

title(sprintf('Detector B (SNR = %d dB)', SNR_dB), ...
    'FontSize',12);

axis square;

%% 4 — Detector B at -30 dB
subplot(1,5,4);

imagesc(Score_2(Fpos,:));
set(gca,'YDir','normal');

xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);

yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});

title(sprintf('Detector B (SNR = %d dB)', SNR_dB_2), ...
    'FontSize',12);

axis square;

%% 5 — coloration / EQ
subplot(1,5,5);

hold on;
grid on;
box on;

yyaxis left;

plot(f_norm, Prow_blind(Fpos), '-', ...
    'LineWidth',1.1, ...
    'DisplayName','raw PSD (median)');

plot(f_norm, Prow_s(Fpos), '--', ...
    'LineWidth',1.2, ...
    'DisplayName','smoothed PSD (used for EQ)');

ylabel('Power (arb. units)','FontSize',11);

yyaxis right;

plot(f_norm, PSD_pred(Fpos), '-.', ...
    'LineWidth',1.2, ...
    'DisplayName','after EQ (pred., \approx 1)');

plot(f_norm, PSD_after_true(Fpos), '-', ...
    'LineWidth',1.2, ...
    'DisplayName','after EQ (re-est.)');

plot(f_norm, gEQ(Fpos), ':', ...
    'LineWidth',1.4, ...
    'DisplayName','EQ gain g(f)');

ylabel('After-EQ / gain','FontSize',11);

xlabel('Frequency (norm.)','FontSize',11);

title('Blind noise coloration and equalization', ...
    'FontSize',12);

legend('Location','best');

axis square;
hold off;

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Save
%  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fig_folder = fullfile(fileparts(mfilename('fullpath')), 'fig');

if ~exist(fig_folder, 'dir')
    mkdir(fig_folder);
end


exporter_bttb(gcf,fullfile(fig_folder, 'Fig4.png'));

close(gcf);
end
