function Score = toeplitz_score_wss_blind(Fx, Wt, Wf, Llag, sigma_lag, ...
    sigEQ_f, qmin, qmax, epsEQ, epsReg, sigE_f, sigE_t, kMAD, ...
    sigS_f, sigS_t, apod_f, trim_prct)
% TOEPLITZ_SCORE_WSS_BLIND Compute Detector B saliency under colored noise.
%
% Inputs
%   Fx        : complex STFT of size F x T
%   Wt        : half-width of the local time patch in frames
%   Wf        : half-width of the local frequency band in bins
%   Llag      : largest temporal lag included in the score
%   sigma_lag : standard deviation of the Gaussian lag weights
%
% Optional explicit parameters
%   sigEQ_f   : frequency smoothing of the blind power profile
%   qmin      : lower percentile used to clamp the power profile
%   qmax      : upper percentile used to clamp the power profile
%   epsEQ     : numerical floor used in the frequency equalization
%   epsReg    : eigenvalue floor used in the temporal normalization
%   sigE_f    : frequency smoothing of the energy map
%   sigE_t    : time smoothing of the energy map
%   kMAD      : threshold coefficient used in the energy mask
%   sigS_f    : reserved for compatibility (no final smoothing)
%   sigS_t    : reserved for compatibility (no final smoothing)
%   apod_f    : width of the frequency apodization
%   trim_prct : percentile used to trim covariance products
%
% Output
%   Score     : F x T Toeplitz-in-time saliency map
%
% The function can be called with the five main parameters. In that case,
% the default values used in the synthetic experiments are applied.
%
% Author: Quentin Legros

    if nargin == 5
        % Default parameters used in the synthetic experiments
        sigEQ_f   = 6;
        qmin      = 5;
        qmax      = 95;
        epsEQ     = 1e-10;
        epsReg    = 1e-9;
        sigE_f    = 2;
        sigE_t    = 2;
        kMAD      = 2.5;
        sigS_f    = 1.2;
        sigS_t    = 1.2;
        apod_f    = 10;
        trim_prct = 95;
    elseif nargin ~= 17
        error(['toeplitz_score_wss_blind requires either the five main ' ...
            'inputs or all seventeen inputs.']);
    end

    [F, T] = size(Fx);
    L0 = 2 * Wt + 1;

    if Wt < 0 || Wt ~= floor(Wt)
        error('Wt must be a nonnegative integer.');
    end

    if Wf < 0 || Wf ~= floor(Wf)
        error('Wf must be a nonnegative integer.');
    end

    if Llag < 0 || Llag ~= floor(Llag)
        error('Llag must be a nonnegative integer.');
    end

    if L0 > T
        error('The temporal patch is longer than the STFT record.');
    end

    %% Blind frequency equalization

    % Robust power estimate for each frequency row
    Prow = median(abs(Fx).^2, 2);

    % Gaussian smoothing of the frequency profile
    if sigEQ_f > 0
        k = max(1, ceil(3 * sigEQ_f));
        kernel_f = exp(-((-k:k).^2) / (2 * sigEQ_f^2));
        kernel_f = kernel_f / sum(kernel_f);
        Prow_s = conv(Prow, kernel_f', 'same');
    else
        Prow_s = Prow;
    end

    % Robust clamping of very small and very large values
    lower_bound = prctile(Prow_s, qmin);
    upper_bound = prctile(Prow_s, qmax);

    Prow_s = min(max(Prow_s, lower_bound), upper_bound);
    Prow_s = max(Prow_s, epsEQ);

    % Row-wise equalization of the complex STFT
    gain = 1 ./ sqrt(Prow_s + epsEQ);
    Fx_eq = Fx .* (gain * ones(1, T));

    %% Energy map and blind noise mask

    Energy = abs(Fx_eq).^2;

    % Separable Gaussian smoothing of the energy map
    if sigE_f > 0
        kf = max(1, ceil(3 * sigE_f));
        kernel_Ef = exp(-((-kf:kf)'.^2) / (2 * sigE_f^2));
        kernel_Ef = kernel_Ef / sum(kernel_Ef);
    else
        kernel_Ef = 1;
    end

    if sigE_t > 0
        kt = max(1, ceil(3 * sigE_t));
        kernel_Et = exp(-((-kt:kt).^2) / (2 * sigE_t^2));
        kernel_Et = kernel_Et / sum(kernel_Et);
    else
        kernel_Et = 1;
    end

    Energy = conv2(kernel_Ef, kernel_Et, Energy, 'same');

    % High-energy coefficients are treated as probable signal coefficients
    Mask_high = false(F, T);

    for t = 1:T
        energy_column = Energy(:, t);
        median_energy = median(energy_column);
        mad_energy = median(abs(energy_column - median_energy)) + 1e-12;

        Mask_high(:, t) = ...
            energy_column >= median_energy + kMAD * mad_energy;
    end

    % Low-energy coefficients are used to estimate the noise covariance
    Mask_low = ~Mask_high;

    %% Blind temporal covariance estimation

    r_tau = zeros(2 * L0 - 1, 1);

    for tau = -(L0 - 1):(L0 - 1)

        tmin = 1 + max(0, tau);
        tmax = T - max(0, -tau);

        if tmax < tmin
            continue;
        end

        Fx_1 = Fx_eq(:, tmin:tmax);
        Fx_2 = Fx_eq(:, tmin - tau:tmax - tau);

        valid = Mask_low(:, tmin:tmax) & ...
            Mask_low(:, tmin - tau:tmax - tau);

        products = Fx_1 .* conj(Fx_2);
        products = products(valid);

        if isempty(products)
            continue;
        end

        % Remove the largest covariance products
        threshold = prctile(abs(products), trim_prct);
        products = products(abs(products) <= threshold);

        % Remove possible non-finite values
        products = products( ...
            isfinite(real(products)) & isfinite(imag(products)));

        if ~isempty(products)
            r_tau(tau + L0) = mean(products);
        end
    end

    % Toeplitz temporal covariance matrix
    first_column = r_tau(L0:end);
    first_row = flipud(r_tau(1:L0)).';

    R_time = toeplitz(first_column, first_row);
    R_time = (R_time + R_time') / 2;

    % Positive-semidefinite projection and inverse square root
    [U, D] = eig(R_time);
    eigenvalues = max(real(diag(D)), epsReg);

    R_inv_sqrt = U * diag(1 ./ sqrt(eigenvalues)) * U';

    %% Small-lag weighting matrix

    [row_index, column_index] = ndgrid(1:L0, 1:L0);
    lag_matrix = column_index - row_index;

    Wlag = exp(-(lag_matrix.^2) / ...
        (2 * max(sigma_lag, 1e-12)^2));

    Wlag(abs(lag_matrix) > Llag) = 0;

    %% Local Toeplitz-in-time score

    Score = zeros(F, T);

    for t = (Wt + 1):(T - Wt)

        tmin = t - Wt;
        tmax = t + Wt;

        for f = 1:F

            fmin = max(1, f - Wf);
            fmax = min(F, f + Wf);

            % Local frequency-by-time patch
            patch = Fx_eq(fmin:fmax, tmin:tmax);

            % Temporal normalization of the patch
            patch_white = patch * conj(R_inv_sqrt);

            % Band-averaged temporal Gram matrix
            G = (patch_white' * patch_white) / size(patch_white, 1);

            % Weighted energy carried by the selected temporal lags
            weighted_energy = sum(sum(Wlag .* abs(G).^2));

            % The diagonal is excluded from the numerator
            diagonal_energy = sum(abs(diag(G)).^2);

            numerator = max(weighted_energy - diagonal_energy, 0);
            denominator = diagonal_energy + 1e-12;

            Score(f, t) = sqrt(numerator / denominator);
        end
    end

    %% Final mask, frequency apodization and smoothing
    % Keep only coefficients selected by the energy mask
    Score = Score .* Mask_high;

    
    % Cosine apodization near the frequency boundaries
    apodization = ones(F, 1);

    if apod_f > 0
        r = (0:apod_f - 1)';
        edge = 0.5 * ...
            (1 - cos(pi * (r + 1) / (apod_f + 1)));

        apodization(1:apod_f) = edge;
        apodization(end - apod_f + 1:end) = flipud(edge);
    end

    Score = (apodization * ones(1, T)) .* Score;
end
