function tf = fsst_ridge_dp(x, M, L, K, lambda, maxJump, smooth_f)
% FSST_RIDGE_DP  Ridge tracking on FSST magnitude with dynamic programming.
%   tf = fsst_ridge_dp(x, M, L, K, lambda, maxJump, smooth_f)

    % --- defaults robustes ---
    if nargin < 4 || isempty(K),        K = 1; end
    if nargin < 5 || isempty(lambda),   lambda = 1.0; end
    if nargin < 6 || isempty(maxJump),  maxJump = max(2, round(0.02*(M/2))); end
    if nargin < 7 || isempty(smooth_f), smooth_f = 1.0; end

    x = x(:);

    % 1) FSST si dispo, sinon STFT (grille cohérente M/2)
    useFSST = (exist('fsst','file') == 2);
    if useFSST
        try
            [S_fsst, F_fsst] = fsst(x);
        catch
            [S_fsst, F_fsst] = fsst(x, 1);
        end
        Tmag   = abs(S_fsst);
        F_axis = F_fsst(:).';
        if ~issorted(F_axis), [F_axis, idx] = sort(F_axis); Tmag = Tmag(idx,:); end
        Nf_out   = floor(M/2);
        F_target = linspace(0, pi, Nf_out);
        Tmag_rs  = zeros(Nf_out, size(Tmag,2));
        for t = 1:size(Tmag,2)
            Tmag_rs(:,t) = interp1(F_axis, Tmag(:,t), F_target, 'linear', 0);
        end
        Tmag = Tmag_rs;
    else
        [tfr] = tfrgab2(x, M, L);
        Tmag  = abs(tfr(1:floor(M/2), :));
    end

    % 2) lissage fréquentiel léger
    if smooth_f > 0
        k  = max(1, ceil(3*smooth_f));
        gf = exp(-((-k:k)'.^2)/(2*smooth_f^2)); gf = gf/sum(gf);
        Tmag = conv2(gf, 1, Tmag, 'same');
    end

    % 3) DP multi-ridge via déflaction
    tf = ridge_dp_simple(Tmag, K, lambda, maxJump);
end
