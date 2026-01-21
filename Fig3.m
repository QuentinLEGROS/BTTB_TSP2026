%  Demo (WSS, blind): Clean/Noisy Spectrograms, Blind EQ Profile,
%                     Toeplitz-in-Time Score (2x2 panel)

clearvars; close all; clc;
rng(0,'twister');

%% ------------------------------------------------------------------------
%  Paths
%  ------------------------------------------------------------------------
folder = './';
addpath(folder);
addpath([folder 'tools']);
addpath([folder 'synchrosqueezedSTFT']);
addpath([folder 'BTTB']);   % toeplitz_score_wss_blind.m

%% ------------------------------------------------------------------------
%  Parameters
%  ------------------------------------------------------------------------
L        = 10;
N        = 500;
M        = 1000;
SNR_dB   = -30;

alpha    = 1;
Wt       = 5;
Wf       = (M/2)-1;
Llag     = 5;
sigma_lag= 2.0;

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

%% ------------------------------------------------------------------------
%  Synthesize signal + colored WSS noise
%  ------------------------------------------------------------------------
X        = zeros(N,1);
X(:,1)   = fmsin(N, 0.3, 0.45, 320, 1, 0.3, +1);
x_sig    = sum(X,2);
x_sig    = x_sig / max(abs(x_sig));

w       = randn(N,1);
n_col   = filter(1, [1 -alpha], w);
n_col   = n_col - mean(n_col);
n_col   = n_col / (std(n_col) + 1e-12);

Ex1     = mean(abs(x_sig).^2);
Ex2     = mean(abs(n_col).^2);
hS      = sqrt( Ex1 / (Ex2 * 10^(SNR_dB/10)) );
x       = x_sig + hS*n_col;

%% ------------------------------------------------------------------------
%  STFTs
%  ------------------------------------------------------------------------
Fx          = tfrgab2(x,     M, L);   % (F x T) complex
Fclean      = tfrgab2(x_sig, M, L);
Spect_noisy = abs(Fx).^2;
Spect_clean = abs(Fclean).^2;
[F,T]       = size(Spect_noisy);

%% ------------------------------------------------------------------------
%  Toeplitz-in-time score (blind)
%  ------------------------------------------------------------------------
[Score, aux] = toeplitz_score_wss_blind(Fx, Wt, Wf, Llag, sigma_lag, opts);

%% ------------------------------------------------------------------------
%  Panel (4): Use *actual* EQ from method if available; otherwise recompute
%  ------------------------------------------------------------------------

% --- 1) Try to read from aux (preferred: guarantees identical to method)
have_aux_gain = false;
if exist('aux','var') && isstruct(aux)
    if isfield(aux,'gEQ')
        gEQ = aux.gEQ(:);
        have_aux_gain = true;
    elseif isfield(aux,'g') % common fallback name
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

% --- 2) If missing in aux, recompute exactly like original script
if ~exist('Prow_blind','var') || isempty(Prow_blind)
    Prow_blind = median(abs(Fx).^2, 2);
end

if ~exist('Prow_s','var') || isempty(Prow_s)
    sigEQ = max(0, opts.sigEQ_f);
    if sigEQ > 0
        k   = max(1, ceil(3*sigEQ));
        gk  = exp(-((-k:k).^2)/(2*sigEQ^2));
        gk  = gk / sum(gk);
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

% --- 3) "True after-EQ" curve: apply the *same* gEQ to Fx, then re-estimate PSD
% Use bsxfun for compatibility with older MATLAB versions
Fx_eq = bsxfun(@times, Fx, gEQ);              % (F x T)
PSD_after_true = median(abs(Fx_eq).^2, 2);    % should be ~flat / O(1)

% --- 4) Predicted after-EQ (the "by construction" one, should be ~1)
PSD_pred = (gEQ.^2) .* Prow_s;

% Positive half-band for plotting
Fpos   = 1:floor(F/2);
f_norm = linspace(0, 0.5, numel(Fpos));

%% ------------------------------------------------------------------------
%  Figure: 2×2 panels
%  ------------------------------------------------------------------------
figure(10); clf;

subplot(2,2,1);
imagesc(Spect_clean(Fpos,:));
set(gca,'YDir','normal');
xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);
yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});
title('Clean spectrogram (reference)','FontSize',12);
axis square;

subplot(2,2,2);
imagesc(Spect_noisy(Fpos,:));
set(gca,'YDir','normal');
xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);
yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});
title(sprintf('Noisy spectrogram (SNR = %d dB)', SNR_dB),'FontSize',12);
axis square;

subplot(2,2,3);
imagesc(Score(Fpos,:));
set(gca,'YDir','normal');
xlabel('Time (frames)','FontSize',11);
ylabel('Frequency (norm.)','FontSize',11);
yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});
title('Toeplitz-in-time score (blind)','FontSize',12);
axis square;

subplot(2,2,4);
hold on; grid on; box on;

% Left axis: raw/smoothed PSD (big dynamic range, like in your original)
yyaxis left;
plot(f_norm, Prow_blind(Fpos), '-',  'LineWidth', 1.1, 'DisplayName','raw PSD (median)');
plot(f_norm, Prow_s(Fpos),     '--', 'LineWidth', 1.2, 'DisplayName','smoothed PSD (used for EQ)');
ylabel('Power (arb. units)','FontSize',11);

% Right axis: "normalized-like-original" curves around 1, so visible
yyaxis right;
plot(f_norm, PSD_pred(Fpos),        '-.', 'LineWidth', 1.2, 'DisplayName','after EQ (pred., \approx 1)');
plot(f_norm, PSD_after_true(Fpos),  '-',  'LineWidth', 1.2, 'DisplayName','after EQ (re-est.)');

% Also plot the actual gain (same axis; typically O(0.1..10), OK)
plot(f_norm, gEQ(Fpos),            ':',  'LineWidth', 1.4, 'DisplayName','EQ gain g(f)');
ylabel('After-EQ / gain','FontSize',11);

xlabel('Frequency (norm.)','FontSize',11);
title('Blind noise coloration and equalization','FontSize',12);

legend('Location','best');
axis tight;
hold off;

% End of file
