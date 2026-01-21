function [Score, aux] = toeplitz_score_white(SpectFull, L, Wt, Cinvhalf_opt)
% TOEPLITZ_SCORE_WHITE — Local Toeplitz-deviation saliency in the white-noise regime
% ------------------------------------------------------------------------------
% What this function does
% -----------------------
% Computes the “Toeplitz-deviation” score used in the paper:
%   "Breaking Toeplitz to See Ridges"
% for the white (or pre-whitened) noise regime. Under circular white noise,
% the frequency–frequency covariance of spectrogram patches is Toeplitz. This
% function measures deviation from that model on short time neighborhoods.
%
% Algorithm (exactly as in the reference scripts)
% -----------------------------------------------
% 1) Per-frequency mean centering of each patch.
% 2) Frequency whitening via C^{-1/2} (either provided or internally estimated
%    once from a synthetic white-noise STFT with the same dimensions).
% 3) Local sample covariance C = (Patch_white * Patch_white^T)/Lt.
% 4) Projection onto the Toeplitz subspace by diagonal averaging, i.e., build
%    C_toep whose entries depend only on (j-i).
% 5) Per-row score: || C(f,:) - C_toep(f,:) ||_2.
%
% Inputs
% ------
% SpectFull   : (F x T) power spectrogram |F_x|^2 (full or half band).
% L           : STFT window length (samples).
% Wt          : Half time width (frames) of the local patch; default: 5.
% Cinvhalf_opt: (optional) precomputed whitening matrix C^{-1/2} (F x F).
%               If empty or omitted, an internal estimate is computed once
%               from a synthetic white-noise STFT with the same (F,T,L).
%
% Outputs
% -------
% Score : (F x T) Toeplitz-deviation saliency; larger = stronger deviation.
% aux   : struct with fields
%         - C_inv_sqrt : (F x F) the whitening operator used (C^{-1/2})
%         - F, T, L, Wt: dimensions and hyperparameters (for traceability)
%
% Notes
% -----
% - This implementation follows the paper’s Detector A (white-noise case).
% - Provide Cinvhalf_opt when you have a noise-only excerpt and want to use
%   its frequency covariance for whitening; otherwise, the function builds
%   C^{-1/2} from a synthetic white-noise STFT of compatible size.
%
% Author  : Quentin Legros — quentin.legros@univ-orleans.fr
% License : For reproducible research; redistribute with this header intact.
% ------------------------------------------------------------------------------

    if nargin < 3 || isempty(Wt), Wt = 5; end

    [F, T] = size(SpectFull);
    M      = F;  % frequency grid used for the (synthetic) noise STFT

    % ---------- 1) Build/obtain C^{-1/2} (exactly like the reference script) ----------
    if nargin >= 4 && ~isempty(Cinvhalf_opt)
        C_inv_sqrt = Cinvhalf_opt;
    else
        % Signal length that yields T frames with hop=1 for a window of length L
        Nsig = T + L - 1;
        y = randn(Nsig,1);
        y = y ./ sum(y);                        % same normalization as in the scripts

        tfr_noise   = tfrgab2(y, M, L);
        SpectNoise  = abs(tfr_noise(1:M,:)).^2;
        Tn          = size(SpectNoise,2);

        % Row-wise centering (mean over columns), as in the scripts
        SpectNoise_c = SpectNoise - mean(SpectNoise, 2);
        C_freq_noise = (SpectNoise_c * SpectNoise_c.') / Tn;

        % Eigen-decomposition and inverse square-root (D+eps)^(-1/2)
        [V,D]      = eig(C_freq_noise);
        inv_sqrt_D = diag(1 ./ sqrt(diag(D) + eps));
        C_inv_sqrt = V * inv_sqrt_D * V.';      % whitening operator C^{-1/2}
    end

    % ---------- 2) Local Toeplitz-deviation score over time frames ----------
    Score = zeros(F, T);

    for t = 1:T
        % Local time patch [t-Wt, ..., t+Wt] (clamped to [1..T])
        tmin  = max(1, t - Wt);
        tmax  = min(T, t + Wt);
        patch = SpectFull(:, tmin:tmax);

        % Row-wise mean centering (exactly mean(patch,2))
        patch = patch - mean(patch, 2);

        % Whitening and local frequency–frequency covariance
        patch_white = C_inv_sqrt * patch;
        Lt = size(patch_white, 2);
        C  = (patch_white * patch_white') / Lt;

        % ---- Diagonal averages mu(d), for d = -(F-1)..+(F-1) ----
        % mu(F + d) stores the average of diagonal offset d (j-i = d).
        mu = zeros(2*F-1,1);
        % d >= 0 : i=1..F-d,  j=i+d
        for d = 0:(F-1)
            s = 0.0;
            for i = 1:(F-d)
                s = s + C(i, i+d);
            end
            mu(d+F) = s / (F - d);
        end
        % d < 0 : i=1-d..F,  j=i+d  (d is negative)
        for d = -(F-1):-1
            s = 0.0;
            ii1 = 1 - d;   % = 1+|d|
            for i = ii1:F
                s = s + C(i, i+d);
            end
            mu(d+F) = s / (F + d);  % (F - |d|)
        end

        % ---- Reconstruct the Toeplitz projection C_toep from the diagonal means ----
        % Equivalently: C_toep = toeplitz(mu(F:end), flipud(mu(1:F)))
        C_toep = zeros(F,F);
        for i = 1:F
            for j = 1:F
                d = j - i;                  % diagonal offset
                C_toep(i,j) = mu(d + F);    % index into mu via (F + d)
            end
        end

        % Per-row deviation (l2-norm of the difference to its Toeplitz projection)
        diffMat    = C - C_toep;
        Score(:,t) = sqrt(sum(abs(diffMat).^2, 2));
    end

    % ---------- Auxiliary outputs ----------
    aux = struct();
    aux.C_inv_sqrt = C_inv_sqrt;
    aux.F          = F;
    aux.T          = T;
    aux.L          = L;
    aux.Wt         = Wt;
end
