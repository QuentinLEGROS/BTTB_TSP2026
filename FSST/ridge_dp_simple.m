function tf = ridge_dp_simple(Tmag, K, lambda, maxJump, suppress_w)
% RIDGE_DP_SIMPLE  Multi-ridge tracking by dynamic programming + deflation.

    if nargin < 5 || isempty(suppress_w), suppress_w = 3; end

    Tmag = double(Tmag);
    [F, T] = size(Tmag);
    K = max(1, min(K, F));   % sécurité si K trop grand

    tf = zeros(T, K);
    W  = Tmag;               % copie déflatable

    for k = 1:K
        % --- DP forward ---
        score = -inf(F, T);
        prev  = zeros(F, T, 'int32');

        score(:,1) = W(:,1);

        for t = 2:T
            for f = 1:F
                p1 = max(1, f - maxJump);
                p2 = min(F, f + maxJump);

                % *** Calcul explicite des candidats (pas de diffusions implicites) ***
                best_val = -inf;
                best_idx = p1;
                for pr = p1:p2
                    cand = score(pr, t-1) - lambda*abs(pr - f);
                    if cand > best_val
                        best_val = cand;
                        best_idx = pr;
                    end
                end

                score(f,t) = W(f,t) + best_val;
                prev(f,t)  = int32(best_idx);
            end
        end

        % --- backtracking ---
        [~, fT] = max(score(:,T));
        path = zeros(T,1,'int32');
        path(T) = fT;
        for t = T:-1:2
            path(t-1) = prev(path(t), t);
        end
        tf(:,k) = double(path);

        % --- déflaction autour du ridge extrait ---
        for t = 1:T
            f = tf(t,k);
            p1 = max(1, f - suppress_w);
            p2 = min(F, f + suppress_w);
            W(p1:p2, t) = 0;
        end
    end
end
