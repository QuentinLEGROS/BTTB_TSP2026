function [Score, aux] = toeplitz_score_wss_blind(Fx, Wt, Wf, Llag, sigma_lag, varargin)
% TOEPLITZ_SCORE_WSS_BLIND — Blind Toeplitz-in-time saliency under WSS noise
% ------------------------------------------------------------------------------
% What this function does
% -----------------------
% Computes the “Toeplitz-in-time” score used in the paper:
%   "Breaking Toeplitz to See Ridges"
% for wide-sense stationary (possibly colored) noise, **without** needing a
% noise-only segment. All statistics are learned blindly from the mixture STFT.
%
% High-level algorithm
% --------------------
% 1) Robust row-wise equalization (frequency coloration removal):
%    median over time of |Fx|^2 per row → smooth/clamp → g(f)=1/sqrt(PSD(f)).
% 2) Energy pre-gating on the equalized STFT to find “probable noise” bins
%    (median+MAD per column after light 2-D Gaussian smoothing).
% 3) Learn a small time-lag covariance R_time (Toeplitz) from those noise bins,
%    with percentile trimming and PSD projection, then build R_time^{-1/2}.
% 4) For each TF patch (band ±Wf around f, time ±Wt around t):
%       Bw = B * R_time^{-1/2};
%       Gt = (Bw' * Bw) / (#rows of Bw)   % band-averaged time Gram
%    Compute a small-lag, off-diagonal energy (weighted Gaussian on lags) and
%    normalize by the diagonal energy → Score(f,t).
% 5) Final cosmetic gating (energy mask), frequency apodization at borders,
%    and light 2-D Gaussian smoothing of the score.
%
% Inputs
% ------
% Fx        : (F x T) **complex** STFT of the mixture (only input used).
% Wt        : Half time width of the local patch (frames) → L0 = 2*Wt+1.
% Wf        : Half frequency bandwidth of the local patch (bins).
% Llag      : Keep only time-lags |τ| ≤ Llag in the discrepancy.
% sigma_lag : Std-dev of the Gaussian weights over lags.
% varargin{1} (optional struct 'opts') to override defaults below.
%
% Options (defaults)
% ------------------
%   sigEQ_f=6, qmin=5, qmax=95, epsEQ=1e-10, epsReg=1e-9,
%   sigE_f=2, sigE_t=2, kMAD=2.5, sigS_f=1.2, sigS_t=1.2, apod_f=10,
%   trim_prct=95  % percentile trimming when estimating R_time
%
% Outputs
% -------
% Score : (F x T) nonnegative saliency; larger = stronger departure from
%         Toeplitz-in-time near small lags (indicative of deterministic content).
% aux   : struct with useful by-products:
%         • g        : (F x 1) blind equalization gain
%         • Rinvhalf : (L0 x L0) time-lag whitening matrix R_time^{-1/2}
%         • Wlag     : (L0 x L0) small-lag weighting window
%         • E        : (F x T) smoothed energy map used for gating
%         • params   : struct with Wt, Wf, Llag, sigma_lag, L0
%         • opts     : the final options used
%
% Notes
% -----
% • Completely blind: only Fx is used; no calibration segment required.
% • Equalization flattens colored spectra row-wise to better match the WSS null.
% • The score is designed to be a *structural saliency*, not a magnitude map.
%
% Author  : Quentin Legros — quentin.legros@univ-orleans.fr
% License : For reproducible research; keep this header intact if redistributed.
% ------------------------------------------------------------------------------

    % --------- default options ----------
    opts.sigEQ_f  = 6;    opts.qmin = 5;   opts.qmax = 95;  opts.epsEQ = 1e-10;
    opts.epsReg   = 1e-9;
    opts.sigE_f   = 2;    opts.sigE_t = 2; opts.kMAD  = 2.5;
    opts.sigS_f   = 1.2;  opts.sigS_t = 1.2;
    opts.apod_f   = 10;
    opts.trim_prct = 95;  % trimming (percentile on |z|) for R_time learning

    % --------- optional user overrides ----------
    if ~isempty(varargin)
        user = varargin{1};
        if ~isempty(user) && isstruct(user)
            fns = fieldnames(user);
            for k = 1:numel(fns), opts.(fns{k}) = user.(fns{k}); end
        end
    end

    [F,T] = size(Fx);
    L0    = 2*Wt + 1;   % temporal patch length

    % --------------------- Blind, robust frequency equalization ---------------------
    % Median over time (robust PSD estimate per row), then smooth+clamp → g(f).
    Prow   = median(abs(Fx).^2, 2);                   % (F x 1)
    Prow_s = smooth1d_gauss(Prow, opts.sigEQ_f);
    lo     = prctile(Prow_s, opts.qmin);
    hi     = prctile(Prow_s, opts.qmax);
    Prow_s = min(max(Prow_s, lo), hi);
    Prow_s = max(Prow_s, opts.epsEQ);

    g      = 1 ./ sqrt(Prow_s + opts.epsEQ);         % EQ gain (F x 1)
    Fx_eq  = Fx .* (g * ones(1,T));                  % row-wise equalization

    % --------------------- Energy pre-gating (on equalized STFT) --------------------
    % Light 2-D smoothing → columnwise median+MAD threshold → high/low energy masks.
    E0  = abs(Fx_eq).^2;
    E   = gauss2d(E0, opts.sigE_f, opts.sigE_t);

    Mask_high = false(F,T);
    for tt = 1:T
        col = E(:,tt); med = median(col);
        mad = median(abs(col-med)) + 1e-12;
        Mask_high(:,tt) = (col >= med + opts.kMAD*mad);  % “probable signal”
    end
    Mask_low = ~Mask_high;                                % “probable noise”

    % --------------------- Learn time-lag kernel R_time (blind) ---------------------
    % Use only low-energy bins, with percentile trimming, then enforce PSD and
    % add a numerical floor before taking inverse square-root.
    r_tau = zeros(2*L0-1,1);
    for tau = -(L0-1):(L0-1)
        tmin = 1 + max(0,tau); tmax = T - max(0,-tau);
        if tmax >= tmin
            A = Fx_eq(:, tmin:tmax);
            B = Fx_eq(:, tmin - tau : tmax - tau);
            M = Mask_low(:, tmin:tmax) & Mask_low(:, tmin - tau : tmax - tau);

            Z = A .* conj(B);
            z = Z(M);  % keep only “noise” bins
            if ~isempty(z)
                % percentile trimming for robustness
                thr = prctile(abs(z), opts.trim_prct);
                z   = z(abs(z) <= thr);
                % complex mean (drop non-finite just in case)
                z   = z(isfinite(real(z)) & isfinite(imag(z)));
                if ~isempty(z)
                    r_tau(tau + L0) = mean(z);
                else
                    r_tau(tau + L0) = 0;
                end
            else
                r_tau(tau + L0) = 0;
            end
        end
    end
    R_time = toeplitz(r_tau(L0:end), flipud(r_tau(1:L0)));
    R_time = (R_time + R_time')/2;                    % Hermitian symmetrization
    [U,Sv] = eig(R_time);
    lam    = max(real(diag(Sv)), opts.epsReg);        % PSD projection + floor
    Rinvhalf = U * diag(1./sqrt(lam)) * U';           % (L0 x L0) right-whitening

    % --------------------- Small-lag weights (|τ| ≤ Llag) ---------------------------
    [I,J] = ndgrid(1:L0,1:L0);
    lags  = J - I;
    Wlag  = exp( -(lags.^2)/(2*max(sigma_lag,1e-12)^2) );
    Wlag(abs(lags) > Llag) = 0;

    % --------------------- Score: weighted small-lag off-diag energy ----------------
    Score = zeros(F,T);
    for t = (Wt+1):(T-Wt)
        tmin = t - Wt; tmax = t + Wt;
        for f = 1:F
            fmin = max(1, f - Wf); fmax = min(F, f + Wf);
            B  = Fx_eq(fmin:fmax, tmin:tmax);        % (2Wf+1) x L0 local patch
            Bw = B * Rinvhalf;                       % time-lag whitening
            Gt = (Bw' * Bw) / size(Bw,1);            % (L0 x L0) band-averaged Gram

            % Off-diagonal (small-lag) energy vs diagonal, with Wlag weights
            off = Wlag .* (abs(Gt).^2);
            on  = Wlag .* (abs(diagmat(Gt)).^2);
            num = sum(off(:)) - sum(on(:));          % off-diag only
            num = max(num, 0);
            den = sum(on(:)) + 1e-12;                % normalization
            Score(f,t) = sqrt(num/den);
        end
    end

    % Final gating (energy mask) + frequency apodization + light smoothing
    Mask = false(F,T);
    for tt=1:T
        col = E(:,tt); med = median(col);
        mad = median(abs(col-med)) + 1e-12;
        Mask(:,tt) = (col >= med + opts.kMAD*mad);
    end
    Score = Score .* Mask;

    ap = ones(F,1);
    if opts.apod_f > 0
        r = (0:opts.apod_f-1)'; w = 0.5*(1 - cos(pi*(r+1)/(opts.apod_f+1)));
        ap(1:opts.apod_f) = w; ap(end-opts.apod_f+1:end) = flipud(w);
    end
    Score = (ap*ones(1,T)) .* Score;
    Score = gauss2d(Score, opts.sigS_f, opts.sigS_t);

    % --------------------- auxiliary outputs ---------------------------
    aux = struct();
    aux.g        = g;
    aux.Rinvhalf = Rinvhalf;
    aux.Wlag     = Wlag;
    aux.E        = E;
    aux.params   = struct('Wt',Wt,'Wf',Wf,'Llag',Llag,'sigma_lag',sigma_lag,'L0',L0);
    aux.opts     = opts;
end

% ===================== Local helpers (kept simple and transparent) =====================

function v = smooth1d_gauss(v, sigma)
% SMOOTH1D_GAUSS — 1-D Gaussian smoothing with radius ≈ 3*sigma.
% Input:  v (column vector), sigma ≥ 0
% Output: smoothed v (same size)
    if sigma<=0
        return; 
    end
    k = max(1, ceil(3*sigma));
    g = exp(-((-k:k).^2)/(2*sigma^2)); g = g/sum(g);
    v = conv(v, g, 'same');
end

function G = gauss2d(X,sigf,sigt)
% GAUSS2D — Separable 2-D Gaussian smoothing on matrix X.
% Inputs:  X (F x T), sigf (freq std), sigt (time std)
% Output:  G (same size as X)
    if sigf<=0 && sigt<=0 
        G=X; 
        return; 
    end
    kf = max(1, ceil(3*sigf));
    kt = max(1, ceil(3*sigt));
    if sigf>0
        gf = exp(-((-kf:kf)'.^2)/(2*sigf^2)); gf = gf/sum(gf); 
    else 
        gf=1; 
    end
    if sigt>0
        gt = exp(-(( -kt:kt ).^2)/(2*sigt^2)); 
        gt = gt/sum(gt); 
    else
        gt=1; 
    end
    G = conv2(gf, gt, X, 'same');
end

function D = diagmat(K)
% DIAGMAT — Return a matrix with the diagonal of K and zeros elsewhere.
% Useful for isolating diagonal energy in Gram matrices.
    D = zeros(size(K));
    D(1:size(K,1)+1:end) = diag(K);
end
