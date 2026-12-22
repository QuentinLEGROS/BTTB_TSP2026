function verifier_snr(x,s,cible)
bruit = x-s;
mesure = 20*log10(norm(s)/norm(bruit));
assert(abs(mesure-cible)<1e-7,'SNR mesure incorrect : %g dB',mesure);
assert(norm(real(bruit))>0 && norm(imag(bruit))>0,'Quadrature de bruit absente.');
end
