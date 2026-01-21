 % Example 2 - bat signal analysis
clear all
close all
clc

folder = './';




%% required paths 
addpath(folder);
addpath(strcat([folder 'tools']));
addpath(strcat([folder 'RD']));
addpath(strcat([folder 'BTTB']));
addpath(strcat([folder 'synchrosqueezedSTFT']));
addpath(strcat([folder 'PseudoBay']));
addpath(strcat([folder 'mData']));

addpath('./RRP_alg/');
addpath('./test/');
addpath('./TF_Toolbox/');

load('bat2.mat');

Ncomp = 3;
N = length(x);
L = 9;
M = 512;
M2 = floor(M/2);
t = ((1:N)-1)/Fs*1000; %converted in ms
f = m_axis(M)/M*Fs;


[tfr,stfr]  = tfrsgab2(x, M, L);
spect=abs(tfr(1:M2,:)).^2;



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                          Toeplitz
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


% (Toutes ces options sont effectivement utilisées par toeplitz_score_wss_blind)
opts = struct();
opts.sigEQ_f   = 6;        % lissage gaussien (en bins) du profil PSD pour EQ
opts.qmin      = 5;        % clamp robuste bas  (percentile)
opts.qmax      = 95;       % clamp robuste haut (percentile)
opts.epsEQ     = 1e-10;    % plancher numérique pour éviter division par ~0
opts.epsReg    = 1e-9;     % régularisation (projection PSD) pour le blanchiment temps
opts.sigE_f    = 2;        % lissage (f) de la carte d'énergie (pour gating)
opts.sigE_t    = 2;        % lissage (t) de la carte d'énergie (pour gating)
opts.kMAD      = 2.5;      % seuil colonnaire : med + kMAD * MAD
opts.sigS_f    = 1.2;      % lissage final léger du Score (f)
opts.sigS_t    = 1.2;      % lissage final léger du Score (t)
opts.apod_f    = 10;       % apodisation cosinus aux bords fréquentiels (bins)
opts.trim_prct = 95;       % trimming (percentile) lors de l'estimation de R_time



alpha    = 0.5;             % AR(1) (0 => blanc, >0 => coloré)
Wt       = 20;            % demi-fenêtre temporelle du patch (L0 = 2*Wt+1)
Wf       = 20;            % demi-bande fréquentielle du patch (en bins)
Llag     = 5;             % on mesure l'énergie aux petits retards |d|<=Llag
sigma_lag= 2;           % pondération gaussienne en retard
Fx          = tfrgab2(x,     M, L);         % (F x T) complexe, mélange

[Score, aux] = toeplitz_score_wss_blind(Fx, Wt, Wf, Llag, sigma_lag, opts);
% [Score, ~] = toeplitz_score_white(spect, L, Wt);






figure('Color','w');

% On affiche la demi-bande [0..0.5] pour la lisibilité
Fpos = 1:floor(M/2);

% --- (gauche) Spectrogramme du signal observé ---
subplot(1,2,1);
imagesc( (abs(Fx(Fpos,:))).^1.1 );   % ^1.1 : petit boost de contraste visuel
axis xy;                              % équivalent à set(gca,'YDir','normal')
xlabel('Time (frames)');
ylabel('Frequency (normalized)');
yticks([1 round(numel(Fpos)/2) numel(Fpos)]);
yticklabels({'0','0.25','0.5'});
title('Observed spectrogram');
colormap(parula);
colorbar;
axis tight; axis square;

% --- (droite) Carte de score Toeplitz-in-time ---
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




