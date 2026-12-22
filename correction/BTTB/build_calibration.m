function [C_inv_sqrt, C_freq_noise] = build_calibration(Tframes, M, L)
% BUILD_CALIBRATION
% Compute once the noise covariance and whitening matrix used by Detector A.
%
% Inputs
%   Tframes : number of time frames of the spectrogram to process
%   M       : number of frequency bins
%   L       : STFT window parameter used by tfrgab2
%
% Outputs
%   C_inv_sqrt  : inverse square root of the noise covariance
%   C_freq_noise: estimated frequency-frequency noise covariance
%
% The calculation is identical to the calibration previously performed
% inside toeplitz_score_white.m. The synthetic white-noise realization is
% normalized by its Euclidean norm and MATLAB eps is used as the numerical
% floor in the inverse square root.

if nargin ~= 3
    error('build_calibration requires Tframes, M and L.');
end

if ~isscalar(Tframes) || Tframes < 1 || Tframes ~= floor(Tframes)
    error('Tframes must be a positive integer.');
end

if ~isscalar(M) || M < 1 || M ~= floor(M)
    error('M must be a positive integer.');
end

if ~isscalar(L) || L < 1
    error('L must be a positive scalar.');
end

% Generate a synthetic white-noise record with compatible dimensions.
Nsig = Tframes + L - 1;
y = (randn(Nsig,1) + 1i * randn(Nsig,1)) / sqrt(2);
y = y ./ norm(y);

% Compute its full-band spectrogram.
Fx_noise = tfrgab2(y, M, L);
Spect_noise = abs(Fx_noise(1:M,:)).^2;
Tnoise = size(Spect_noise,2);

% Estimate the frequency-frequency covariance after row-wise centering.
Spect_noise = Spect_noise - mean(Spect_noise,2);
C_freq_noise = (Spect_noise * Spect_noise.') / Tnoise;

% Compute the inverse square root used for whitening.
[V,D] = eig(C_freq_noise);
inv_sqrt_D = diag(1 ./ sqrt(diag(D) + eps));
C_inv_sqrt = V * inv_sqrt_D * V.';

end
