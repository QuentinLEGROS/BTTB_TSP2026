function [W,noms] = calibrations_A(T,M,L)
% Meme construction que Fig1_controle. Le premier tirage sert de prefixe.
n = T+L-1;
extra = 10000-n;
y = (randn(n,1)+1i*randn(n,1))/sqrt(2);
yLong = [y; (randn(extra,1)+1i*randn(extra,1))/sqrt(2)];
W = cell(1,4);
W{1} = calibration(y,M,L);
W{2} = calibration(real(y),M,L);
W{3} = calibration(yLong,M,L);
W{4} = calibration(real(yLong),M,L);
noms = {sprintf('C%d',n),sprintf('R%d',n),'C10000','R10000'};
end

function W = calibration(y,M,L)
% Calcul de build_calibration.m, avec le tirage fourni en entree.
y = y/norm(y);
S = abs(tfrgab2(y,M,L)).^2;
assert(isequal(size(S),[M numel(y)]),'Longueur de calibration incorrecte.');
S = S-mean(S,2);
C = (S*S.')/size(S,2);
[V,D] = eig(C);
d = diag(D);
assert(isreal(d) && all(d+eps>0),'Valeurs propres invalides.');
W = V*diag(1./sqrt(d+eps))*V.';
assert(isreal(W) && all(isfinite(W(:))),'Blanchiment invalide.');
end
