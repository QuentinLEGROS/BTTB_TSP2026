function Score = toeplitz_score_white(SpectFull, Wt, C_inv_sqrt)
% TOEPLITZ_SCORE_WHITE Compute Detector A saliency for white or calibrated noise.
%
% Inputs
%   SpectFull  : full-band power spectrogram of size F x T
%   Wt         : half-width of the local time patch in frames
%   C_inv_sqrt : precomputed F x F calibration matrix returned by
%                build_calibration.m
%
% Output
%   Score       : F x T frequency-Toeplitz deviation map
%
% The calibration is intentionally computed outside this function so that
% the same matrix can be reused for every realization in a Monte Carlo loop.
%
% Author: Quentin Legros

    if nargin ~= 3
        error('toeplitz_score_white requires SpectFull, Wt and C_inv_sqrt.');
    end

    [F, T] = size(SpectFull);

    if isempty(Wt) || ~isscalar(Wt) || Wt < 0 || Wt ~= floor(Wt)
        error('Wt must be a nonnegative integer.');
    end

    if ~isequal(size(C_inv_sqrt), [F F])
        error('C_inv_sqrt must be an F-by-F matrix matching SpectFull.');
    end

    % Local Toeplitz-deviation score over time frames
    Score = zeros(F, T);

    for t = 1:T
        % Local time patch [t-Wt, ..., t+Wt] (clamped to [1..T])
        tmin  = max(1, t - Wt);
        tmax  = min(T, t + Wt);
        patch = SpectFull(:, tmin:tmax);

        % Row-wise mean centering
        patch = patch - mean(patch, 2);

        % Whitening and local frequency–frequency covariance
        patch_white = C_inv_sqrt * patch;
%         patch_white = patch;
        Lt = size(patch_white, 2);
        C  = (patch_white * patch_white') / Lt;

        % Diagonal averages mu(d), for d = -(F-1)..+(F-1)
        % mu(F + d) stores the average of diagonal offset d (j-i = d).
        mu = zeros(2*F-1,1);
        % d >= 0 : i=1...F-d,  j=i+d
        for d = 0:(F-1)
            s = 0.0;
            for i = 1:(F-d)
                s = s + C(i, i+d);
            end
            mu(d+F) = s / (F - d);
        end
        % d < 0 : i=1-d...F,  j=i+d  (d is negative)
        for d = -(F-1):-1
            s = 0.0;
            ii1 = 1 - d;   % = 1+|d|
            for i = ii1:F
                s = s + C(i, i+d);
            end
            mu(d+F) = s / (F + d);  % (F - |d|)
        end

        % Reconstruct the Toeplitz projection C_toep from the diagonal means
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

end
